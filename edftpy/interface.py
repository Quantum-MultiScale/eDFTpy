import numpy as np
import os

from dftpy.constants import ENERGY_CONV, STRESS_CONV
from edftpy.io import write, read
from edftpy.properties import get_electrostatic_potential

from edftpy.api.parse_config import config2optimizer, config2total_embed, is_cell_cut
from edftpy.mpi import graphtopo, sprint

from edftpy.utils.common import Field, Grid

import edftpy
import dftpy

def import_drivers(calcs = {}):
    """
    Import the engine of different drivers

    Notes:
        Must import driver firstly, before the mpi4py
    """
    if 'GSYSTEM' in calcs :
        config = calcs
        calcs = []
        for key in config :
            if key.startswith('SUB'):
                calc = config[key]['calculator']
                calcs.append(calc)
    fs = "{:>20s} Version : {}\n"
    info = fs.format('eDFTpy', edftpy.__version__)
    info += fs.format('DFTpy', dftpy.__version__)
    #
    try:
        from edftpy.engine import engine_qe
        if 'qe' in calcs or 'pwscf' in calcs or 'qepy' in calcs :
            info += fs.format('QEpy', engine_qe.__version__)
    except Exception as e:
        if 'qe' in calcs or 'pwscf' in calcs or 'qepy' in calcs : raise e
    try:
        from edftpy.engine import engine_castep
        if 'castep' in calcs :
            info += fs.format('Caspytep', engine_castep.__version__)
    except Exception as e:
        if 'castep' in calcs : raise e
    try:
        # Because Environ use same parallel technique as QE, need import after QEpy.
        from edftpy.engine import engine_environ
        if 'environ' in calcs :
            info += fs.format('Environ', engine_environ.__version__)
    except Exception as e:
        if 'environ' in calcs : return e
    return info

def conf2init(conf, parallel = False, **kwargs):
    info = import_drivers(conf)
    graphtopo = init_graphtopo(parallel, info = info, **kwargs)
    return graphtopo

def init_graphtopo(parallel = False, info = None, **kwargs):
    header = '*'*80 + '\n'
    if parallel :
        try :
            from mpi4py import MPI
            from mpi4py_fft import PFFT
            graphtopo.comm = MPI.COMM_WORLD
            header += 'Parallel version (MPI) on {0:>8d} processors\n'.format(graphtopo.comm.size)
        except Exception as e:
            raise e
    else :
        header += 'Serial version on {0:>8d} processor\n'.format(1)
    if graphtopo.is_root:
        #-----------------------------------------------------------------------
        # remove the stopfile
        if os.path.isfile('edftpy_stopfile'): os.remove('edftpy_stopfile')
        #-----------------------------------------------------------------------
    if info is None :
        fs = "{:>20s} Version : {}\n"
        header += fs.format('eDFTpy', edftpy.__version__)
        header += fs.format('DFTpy', dftpy.__version__)
    else :
        header += info
    header += '*'*80
    sprint(header)
    return graphtopo

def optimize_density_conf(config, **kwargs):
    opt = config2optimizer(config, **kwargs)
    opt.optimize()
    #-----------------------------------------------------------------------
    kefunc = opt.gsystem.total_evaluator.funcdicts.get('KE', None)
    if kefunc is not None and kefunc.name.startswith('MIX_'):
        opt.set_kedf_params(level = -1)
        for i, driver in enumerate(opt.drivers):
            if driver is None : continue
            driver.update_workspace(first = True)
        opt.optimize()
    #-----------------------------------------------------------------------
    energy = opt.energy
    sprint('Final energy (a.u.)', energy)
    sprint('Final energy (eV)', energy * ENERGY_CONV['Hartree']['eV'])
    sprint('Final energy (eV/atom)', energy * ENERGY_CONV['Hartree']['eV']/opt.gsystem.ions.nat)
    return opt

def write_cell_cut_sidecar(outfile, driver, optimizer):
    """For a cell-cut fragment, the embedding-potential file alone (.snpy/.pp/.xsf)
    only describes the small cut sub-box - it has no way to know where that box
    sits inside the full periodic simulation cell. Write that placement (shift,
    the full cell's lattice and grid shape) as a small sidecar next to outfile,
    so a downstream reader (e.g. PySCF's cell-cut padding) can reconstruct the
    correct periodicity instead of wrongly treating the cut box itself as
    periodic. See edftpy/mpi/mpi.py's Graph.get_sub_index for the matching
    index convention this shift is meant to be used with."""
    root, _ = os.path.splitext(outfile)
    sidecar = root + ".cellcut.npz"
    np.savez(
        sidecar,
        shift = np.asarray(driver.subcell.grid.shift, dtype = int),
        full_lattice = np.asarray(optimizer.gsystem.grid.lattice),
        full_nr = np.asarray(optimizer.gsystem.grid.nrR, dtype = int),
    )

def cell_cut_own_hartree_pseudo(driver, optimizer, global_grid, index, skip = ()):
    """Own periodic v_H[n_I] + v_PSEUDO[I] of a cell-cut subsystem on its local box, for the terms not in `skip`
    (the embed functionals): density placed on the global cell via index, ions shifted to the global frame,
    cropped back via index. Removed from the written EP so it equals v[n] - v[n_I](KE+XC+H+PP) as without cell-cut."""
    from edftpy.functional import Hartree
    from dftpy.ions import Ions
    rho = np.array(driver.density)
    if rho.ndim == 4 : rho = rho.sum(axis = 0)
    v = np.zeros(rho.shape)
    removed = [key for key in ('HARTREE', 'PSEUDO') if key not in skip]
    if not removed : return v
    density_data = np.zeros(global_grid.nrR)
    density_data[index] = rho
    density_own = Field(global_grid, data=density_data)
    if 'HARTREE' in removed :
        v += np.array(Hartree()(density_own, calcType=['V']).potential)[index]
    if 'PSEUDO' in removed :
        origin = (np.array(driver.subcell.grid.shift) / np.array(global_grid.nrR)) @ np.array(global_grid.lattice)
        ions = Ions(numbers = driver.subcell.ions.numbers,
                    positions = np.array(driver.subcell.ions.positions) + origin,
                    cell = global_grid.lattice)
        pseudo = optimizer.gsystem.total_evaluator.funcdicts['PSEUDO'].restart(grid=global_grid, ions=ions, duplicate=True)
        v += np.array(pseudo(density_own, calcType=['V']).potential)[index]
    sprint("Cell-cut embedpot: own", " + ".join(removed), "removed (written EP = v[n] - v[n_I], all terms)")
    return v

def optimize_embed(config, optimizer, lprint = False, mt = False, **kwargs):
    if not lprint :
        subkeys = [key for key in config if key.startswith('SUB')]
        for keysys in subkeys:
            if config[keysys].get("embedpot", None):
                lprint = True
                break
    if lprint :
        optimizer.set_kedf_params()
        # remove = ['PSEUDO', 'HARTREE', 'KE']
        remove = []
        removed = optimizer.gsystem.total_evaluator.update_functional(remove = remove)
        optimizer.set_global_potential()
        optimizer.gsystem.total_evaluator.update_functional(add = removed)
        has_cell_cut = any(is_cell_cut(config[subkey].get("cell")) for subkey in config if subkey.startswith('SUB'))
        if not mt :
            subkeys = [key for key in config if key.startswith('SUB')]
            for keysys in subkeys:
                if  config[keysys].get("mt", None):
                    mt = True
                    break

        # mt_screening (generating the reference) and mt_neutral_potential (using it, impurity
        # model) both need a Hartree-only global_potential (global(periodic) restricted to the
        # Hartree functional alone) for every driver - see the per-driver loop below.
        # optimizer.gsystem.density is MPI-decomposed across the whole communicator, so this must
        # be computed once here via the existing, already-MPI-safe set_global_potential()
        # machinery - not inside the per-driver loop, where only some ranks execute and a
        # collective gather/broadcast would deadlock.
        need_hartree_only_global = mt and any(
            config[key].get("mt_screening", False) or config[key].get("mt_neutral_potential", None)
            for key in config if key.startswith('SUB')
        )
        hartree_only_global = {}
        if need_hartree_only_global :
            non_hartree_keys = [k for k in optimizer.gsystem.total_evaluator.funcdicts if k != 'HARTREE']
            removed_non_hartree = optimizer.gsystem.total_evaluator.update_functional(remove = non_hartree_keys)
            optimizer.set_global_potential()
            for i, other_driver in enumerate(optimizer.drivers):
                if other_driver is not None :
                    hartree_only_global[i] = other_driver.evaluator.global_potential.copy()
            optimizer.gsystem.total_evaluator.update_functional(add = removed_non_hartree)
            optimizer.set_global_potential()

        for i, driver in enumerate(optimizer.drivers):
            if driver is None : continue
            outfile = config[driver.key]["embedpot"]
            if outfile :
                driver = config2total_embed(config, driver = driver, optimizer = optimizer)
                if driver.technique == 'OF' or driver.comm.rank == 0 or graphtopo.isub is None:
                    removed_sub = driver.total_embed.update_functional(remove = remove)
                    index = optimizer.gsystem.graphtopo.graph.get_sub_index(i, in_global = True)
                    # own KE with gaussian/core density, as in the SCF: dke = v_T[n_I + g_I] - v_T[n_I]
                    dke = 0.0
                    if driver.gaussian_density is not None and 'KE' in driver.total_embed.funcdicts :
                        ke = driver.total_embed.funcdicts['KE']
                        dke = np.array(ke(driver.density + driver.gaussian_density, calcType=['V']).potential) \
                            - np.array(ke(driver.density, calcType=['V']).potential)
                        if not has_cell_cut : dke = dke[(Ellipsis, *index)]
                    if has_cell_cut:
                        graph = optimizer.gsystem.graphtopo.graph
                        grid_shape = np.array(optimizer.gsystem.grid.nrR)
                        global_grid = Grid(optimizer.gsystem.grid.lattice, nr=tuple(grid_shape))
                        index = graph.get_sub_index(i, in_global = True)

                        if mt and config[driver.key].get("mt_neutral_potential", None):
                            fname = config[driver.key]["mt_neutral_potential"]
                            sprint("Using Impurity Model (cell-cut siblings): ", fname)
                            own_cellsplit = config[driver.key].get("cell", {}).get("split")
                            own_is_cut = own_cellsplit is not None and any(x > 0 for x in own_cellsplit)
                            if graphtopo.is_root:
                                neutral_data = read(fname, kind='data', data_type='potential')
                            else:
                                neutral_data = None
                            if own_is_cut:
                                # reference file is either global-cell-sized (generated with this
                                # fragment not cell-split - crop to this fragment's own local cell
                                # via index) or already local-cell-sized (same shape as driver.grid
                                # - use directly, no cropping).
                                if neutral_data is not None and tuple(neutral_data.shape) == tuple(driver.grid.nrR):
                                    neutral_data_local = np.array(neutral_data)
                                elif neutral_data is not None :
                                    neutral_data_local = np.array(neutral_data)[index]
                                else :
                                    neutral_data_local = None
                                neutral_screen_potential = Field(driver.grid, data=neutral_data_local)
                                # HARTREE/PSEUDO/MT on the global cell, cropped back to local cell via index
                                density_data = np.zeros(grid_shape)
                                density_data[index] = np.array(driver.density)
                                density_own = Field(global_grid, data=density_data)
                                hartree_own = np.array(driver.total_embed.funcdicts['HARTREE'](density_own, calcType=['V']).potential)[index]
                                pseudo_own = np.array(driver.total_embed.funcdicts['PSEUDO'](density_own, calcType=['V']).potential)[index]
                                ke_local = np.array(driver.total_embed.funcdicts['KE'](driver.density, calcType=['V']).potential)
                                xc_local = np.array(driver.total_embed.funcdicts['XC'](driver.density, calcType=['V']).potential)
                                subsystem_potential = Field(driver.grid, data=(hartree_own + pseudo_own + ke_local + xc_local))
                                own_hartree_mt = Field(driver.grid, data=hartree_own)
                            else:
                                neutral_screen_potential = Field(global_grid, data=neutral_data)
                                subsystem_potential = driver.total_embed(driver.density, calcType=['V']).potential
                                own_hartree_mt = driver.total_embed.funcdicts['HARTREE'](driver.density, calcType=['V']).potential
                            # v_emb = v[own] - v_bar[own](KE+XC+PSEUDO+HARTREE) + v_H[own](MT) - v_H[own hartree] + v_screen[neutral]
                            potential = (driver.evaluator.global_potential
                                - subsystem_potential
                                + own_hartree_mt
                                - hartree_only_global[i]
                                + neutral_screen_potential)
                            write(outfile, potential - dke, driver.subcell.ions, data_type = 'potential')
                            write_cell_cut_sidecar(outfile, driver, optimizer)
                        elif config[driver.key].get("mt", False) :
                            sprint("Using Cell-cut with MT")
                            # HARTREE/PSEUDO: density placed on global cell via index, mt = global cell, cropped back to local cell via index
                            density_data = np.zeros(grid_shape)
                            density_data[index] = np.array(driver.density)
                            density_own = Field(global_grid, data=density_data)
                            hartree_own = np.array(driver.total_embed.funcdicts['HARTREE'](density_own, calcType=['V']).potential)[index]
                            pseudo_own = np.array(driver.total_embed.funcdicts['PSEUDO'](density_own, calcType=['V']).potential)[index]
                            ke_local = np.array(driver.total_embed.funcdicts['KE'](driver.density, calcType=['V']).potential)
                            xc_local = np.array(driver.total_embed.funcdicts['XC'](driver.density, calcType=['V']).potential)
                            subsystem_potential = Field(driver.grid, data=(hartree_own + pseudo_own + ke_local + xc_local))
                            potential = driver.evaluator.global_potential - subsystem_potential
                            write(outfile, potential - dke, driver.subcell.ions, data_type = 'potential')
                            write_cell_cut_sidecar(outfile, driver, optimizer)

                            if config[driver.key].get("mt_screening", False) :
                                root, ext = os.path.splitext(outfile)
                                screen_outfile = root + ".screen" + ext
                                # v_screen = v_H[own driver's own hartree] - v_H[own](MT)
                                screen_potential = hartree_only_global[i] - Field(driver.grid, data=hartree_own)
                                write(screen_outfile, screen_potential, driver.subcell.ions, data_type='potential')
                        else :
                            sprint("Using Cell-cut")
                            subsystem_potential = -driver.total_embed(driver.density, calcType = ['V']).potential
                            # own HARTREE/PSEUDO not in embed (periodic, global cell, cropped back): v_emb = v[n] - v[n_I](KE+XC+H+PP)
                            own_hp = cell_cut_own_hartree_pseudo(driver, optimizer, global_grid, index,
                                                                 skip = driver.total_embed.funcdicts)
                            potential = driver.evaluator.global_potential - subsystem_potential - own_hp
                            write(outfile, potential - dke, driver.subcell.ions, data_type = 'potential')
                            write_cell_cut_sidecar(outfile, driver, optimizer)
                    else:
                        if mt and config[driver.key].get("mt_neutral_potential", None):
                            fname = config[driver.key]["mt_neutral_potential"]
                            print("Reading MT neutral potential from file:", fname)
                            if graphtopo.is_root:
                                neutral_data = read(fname, kind='data', data_type='potential')
                            else:
                                neutral_data = None
                            if neutral_data is None:
                                subsystem_potential = driver.total_embed(driver.density, calcType=['V']).potential
                                potential = driver.evaluator.global_potential - subsystem_potential[index]
                                write(outfile, potential - dke, driver.subcell.ions, data_type = 'potential')
                            else:
                                print("Using Impurity Model: ", fname)
                                grid_shape = np.array(optimizer.gsystem.grid.nrR)
                                global_grid = Grid(optimizer.gsystem.grid.lattice, nr=tuple(grid_shape))
                                # v_emb,imp = [v[n](KE+XC+PSEUDO+HARTREE) - v_bar[n_I](KE+XC+PSEUDO+HARTREE, MT)]
                                #           + own_hartree_mt - global_hartree_live + v_screen[n_neutral]
                                # own_hartree_mt cancels the Hartree already inside driver.total_embed's own
                                # potential (it includes Hartree, unlike the live evaluator), and
                                # global_hartree_live cancels the Hartree already inside global_potential,
                                # leaving v_emb,imp = v[n](KE+XC+PSEUDO) - v_bar[n_I](KE+XC+PSEUDO, MT) + v_screen[n_neutral].
                                neutral_screen_potential = Field(global_grid, data=neutral_data)
                                subsystem_potential = driver.total_embed(driver.density, calcType=['V']).potential
                                own_hartree_mt = driver.total_embed.funcdicts['HARTREE'](driver.density, calcType=['V']).potential
                                global_hartree_live = hartree_only_global[i]
                                potential = (driver.evaluator.global_potential - subsystem_potential[index]
                                             + own_hartree_mt[index]
                                             - global_hartree_live
                                             + neutral_screen_potential)
                                write(outfile, potential - dke, driver.subcell.ions, data_type = 'potential')
                        else:
                            subsystem_potential = driver.total_embed(driver.density, calcType = ['V']).potential
                            potential = driver.evaluator.global_potential - subsystem_potential[index]
                            write(outfile, potential - dke, driver.subcell.ions, data_type = 'potential')

                        if mt and config[driver.key].get("mt_screening", False) :
                            root, ext = os.path.splitext(outfile)
                            screen_outfile = root + ".screen" + ext
                            # v_screen[n] = v[n](periodic, global - all fragments) - v_bar[n_I](isolated/MT,
                            # own fragment) (Tolle et al. eq 11-12 via appendix eq A3): the Hartree-only
                            # slice of the ordinary embedding formula above, restricted to the Hartree
                            # functional alone. This is what mt_neutral_potential reads back in as the
                            # static neutral reference for the impurity model (EmbedEvaluator.get_embed_potential).
                            own_hartree = driver.total_embed.funcdicts['HARTREE'](driver.density, calcType=['V']).potential
                            screen_potential = hartree_only_global[i] - own_hartree[index]
                            write(screen_outfile, screen_potential, driver.subcell.ions, data_type='potential')

                    # # subsystem own: v_H[n_I], v_PSEUDO[I] (MT if mt), on the embedpot grid
                    # root, ext = os.path.splitext(outfile)
                    # sindex = (Ellipsis, *index)
                    # rho = np.array(driver.density)
                    # nrank = rho.shape[0] if rho.ndim == 4 else 1
                    # for key in ('HARTREE', 'PSEUDO'):
                        # if key not in driver.total_embed.funcdicts : continue
                        # if has_cell_cut and config[driver.key].get("mt", False) :
                            # density_data = np.zeros(rho.shape[:-3] + tuple(grid_shape))
                            # density_data[sindex] = rho
                            # density_own = Field(global_grid, data=density_data, rank=nrank)
                            # v = np.array(driver.total_embed.funcdicts[key](density_own, calcType=['V']).potential)[sindex]
                            # v = Field(driver.grid, data=v, rank=v.shape[0] if v.ndim == 4 else 1)
                        # elif has_cell_cut :
                            # v = driver.total_embed.funcdicts[key](driver.density, calcType=['V']).potential
                        # else :
                            # v = np.array(driver.total_embed.funcdicts[key](driver.density, calcType=['V']).potential)[sindex]
                            # v = Field(driver.evaluator.global_potential.grid, data=v, rank=v.shape[0] if v.ndim == 4 else 1)
                        # write(root + '.' + key.lower() + '.snpy', v, driver.subcell.ions, data_type='potential')
                    driver.total_embed.update_functional(add = removed_sub)
    return

def conf2output(config, optimizer):
    optimize_embed(config, optimizer)
    if config["GSYSTEM"]["density"]['output']:
        sprint("Write Density...")
        outfile = config["GSYSTEM"]["density"]['output']
        write(outfile, optimizer.density, optimizer.gsystem.ions)

    if config["OUTPUT"]["electrostatic_potential"]:
        sprint("Write electrostatic potential...")
        outfile = config["OUTPUT"]["electrostatic_potential"]
        v = get_electrostatic_potential(optimizer.gsystem)
        write(outfile, v, optimizer.gsystem.ions)

    for i, driver in enumerate(optimizer.drivers):
        if driver is None : continue
        outfile = config[driver.key]["density"]['output']
        if outfile :
            if driver.technique == 'OF' or driver.comm.rank == 0 or graphtopo.isub is None:
                write(outfile, driver.density, driver.subcell.ions)

    if "Force" in config["JOB"]["calctype"]:
        sprint("Calculate Force...")
        forces = optimizer.get_forces()
        ############################## Output Force ##############################
        if optimizer.gsystem.graphtopo.is_root:
            sprint("-" * 80)
            fabs = np.abs(forces)
            fmax, fmin, fave = fabs.max(axis = 0), fabs.min(axis = 0), fabs.mean(axis = 0)
            fmsd = (fabs * fabs).mean(axis = 0)
            fstr_f = " " * 4 + "{0:>12s} : {1:< 22.10f} {2:< 22.10f} {3:< 22.10f}"
            sprint(fstr_f.format("Max force (a.u.)", *fmax))
            sprint(fstr_f.format("Min force (a.u.)", *fmin))
            sprint(fstr_f.format("Ave force (a.u.)", *fave))
            sprint(fstr_f.format("MSD force (a.u.)", *fmsd))
            sprint("-" * 80)
        optimizer.gsystem.grid.mp.comm.Barrier()

    if "Stress" in config["JOB"]["calctype"]:
        sprint("Calculate Stress...")
        stress = optimizer.get_stress()
        ############################## Output Stress ##############################
        if optimizer.gsystem.graphtopo.is_root:
            sprint("-" * 80)
            sprint("Total stress (GPa):")
            stress_gpa = stress * STRESS_CONV["Ha/Bohr3"]["GPa"]
            sprint(stress_gpa)
            sprint("-" * 80)
        optimizer.gsystem.grid.mp.comm.Barrier()

    if config["OUTPUT"]["sub_temp"] :
        save = ['D', 'W']
    else :
        save = ['D']
    optimizer.stop_run(save = save)
    return

def __optimize_density_conf_test(config, **kwargs):
    opt = config2optimizer(config, **kwargs)
    opt.optimize()
    #-----------------------------------------------------------------------
    kefunc = opt.gsystem.total_evaluator.funcdicts.get('KE', None)
    if kefunc is not None and kefunc.name.startswith('MIX_'):
        opt.set_kedf_params(level = -1)
        for i, driver in enumerate(opt.drivers):
            if driver is None : continue
            driver.stop_run()
        opt2 = opt
        opt = config2optimizer(config, opt.gsystem.ions, graphtopo = opt.gsystem.graphtopo)
        #-----------------------------------------------------------------------
        for i, driver in enumerate(opt.drivers):
            if driver is None : continue
            if 'KE' in driver.evaluator.funcdicts :
                driver.evaluator.funcdicts['KE'].rhomax = opt2.drivers[i].evaluator.funcdicts['KE'].rhomax
            opt.gsystem.total_evaluator.funcdicts['KE'].rhomax = opt2.gsystem.total_evaluator.funcdicts['KE'].rhomax
        opt.optimize()
    #-----------------------------------------------------------------------
    energy = opt.energy
    sprint('Final energy (a.u.)', energy)
    sprint('Final energy (eV)', energy * ENERGY_CONV['Hartree']['eV'])
    sprint('Final energy (eV/atom)', energy * ENERGY_CONV['Hartree']['eV']/opt.gsystem.ions.nat)
    return opt
