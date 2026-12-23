# -*- coding: utf-8 -*-
"""
Created on Sat Mar 16 13:38:11 2024

@author: cortespea
"""
from matplotlib import pyplot as plt
from numpy.testing import assert_allclose
import biosteam as bst
import numpy as np
import pandas as pd
from biosteam.utils import colors as c
from colorpalette import Color
from scipy import interpolate
from scipy.ndimage import gaussian_filter
from math import sqrt
from warnings import catch_warnings, filterwarnings
from typing import NamedTuple
from . import systems
import os
import re
import pickle
import thermosteam as tmo
from scipy.integrate import romb
from scipy.optimize import minimize
from warnings import warn
from biosteam import report
import openpyxl
import json
from thermosteam.phenomenode import colors as phenomena_colors
import matplotlib.animation as animation
import matplotlib.ticker as ticker

__all__ = (
    'get_variable_profiles',
    'plot_profile',
    'register',
    'all_systems',
    'test_convergence',
    'test_phenomena_based_LA_MeOH_separation',
    'get_steady_state',
    'steady_state_variables_table',
    'specifications_table',
    'system_report',
    'save_all_system_reports',
    'create_tracked_system',
    'variable_convergence_table',
    # 'save_stream_tables_and_specifications',
    'create_graph_theoretic_convergence_gif',
    'create_convergence_plot',
    'get_phenomegraph',
    'create_graphs',
    'create_convergence_gif',
    'plot_oscillating_variables',
    'get_LLE_partition_coefficients',
    'create_graph_direct',
)

# %% Make simulation rigorous to achieve lower tolerances

bst.System.strict_convergence = False
bst.System.default_maxiter = 200
bst.System.default_molar_tolerance = 1e-6
bst.System.default_relative_molar_tolerance = 1e-6
bst.MultiStageEquilibrium.default_optimize_result = False
bst.MultiStageEquilibrium.default_maxiter = 100
bst.MultiStageEquilibrium.default_max_attempts = 0 # 0 for tracking
bst.MultiStageEquilibrium.default_tolerance = 1e-9
bst.MultiStageEquilibrium.default_relative_tolerance = 1e-12
bst.MultiStageEquilibrium.default_algorithms = ('phenomena',)
bst.MultiStageMixerSettlers.default_maxiter = 30 # 50
bst.MultiStageMixerSettlers.default_max_attempts = 0
bst.PhasePartition.B_relaxation_factor = 0
bst.System.default_methods = {i: 'fixed-point' for i in bst.System.default_methods}
# bst.MultiStageEquilibrium.default_methods = {
#     i: (j if i == 'simultaneous correction' else 'fixed-point') # Simultaneous correction is not iterative
#     for i, j in bst.MultiStageEquilibrium.default_methods.items()
# }
tmo.BubblePoint.maxiter = 100 # -> 50 [-]
tmo.DewPoint.maxiter = 100 # -> 50 [-]
tmo.BubblePoint.T_tol = 1e-16 # -> 1e-9 [K]
tmo.DewPoint.T_tol = 1e-16 # -> 1e-9 [K]
tmo.BubblePoint.P_tol = 1e-9 # -> 1e-3 [Pa]
tmo.DewPoint.P_tol = 1e-9 # -> 1e-3 [Pa]
tmo.VLE.T_tol = 1e-12 # -> 5e-8 [K]
tmo.VLE.P_tol = 1e-12 # -> 1. [Pa]
tmo.VLE.maxiter = 50 # -> 20 [-]
tmo.VLE.T_tol = 1e-12 # -> 5e-8 [K]
tmo.VLE.P_tol = 1e-9 # -> 1. [Pa]
tmo.VLE.H_hat_tol = 1e-12 # -> 1e-6 [J/g]
tmo.VLE.S_hat_tol = 1e-12 # -> 1e-6 [J/g/K]
tmo.VLE.V_tol = 1e-12 # -> 1e-6 [mol %]
tmo.VLE.x_tol = 1e-12 # -> 1e-9 [mol %]
tmo.VLE.y_tol = 1e-12 # -> 1e-9 [mol %]
tmo.LLE.shgo_options = dict(f_tol=1e-9, minimizer_kwargs=dict(f_tol=1e-9))
tmo.LLE.differential_evolution_options = {'seed': 0, 'popsize': 12, 'tol': 1e-9}
tmo.LLE.pseudo_equilibrium_outer_loop_options = dict(
    xtol=1e-16, rtol=1e-16, maxiter=200, checkiter=False, 
    checkconvergence=False, convergenceiter=20,
)
tmo.LLE.pseudo_equilibrium_inner_loop_options = dict(
    xtol=1e-12, rtol=1e-16, maxiter=200, checkiter=False,
    checkconvergence=False, convergenceiter=20,
)
tmo.LLE.default_composition_cache_tolerance = 1e-16
tmo.LLE.default_temperature_cache_tolerance = 1e-16
bst.ShortcutColumn.iter_solver_kwargs = dict(
    xtol=1e-16,
    checkiter=False,
    checkconvergence=False, 
    convergenceiter=20,
)

# %% System creation

try:
    images_folder = os.path.join(os.path.dirname(__file__), 'images')
    simulations_folder = os.path.join(os.path.dirname(__file__), 'simulations')
    graphs_folder = os.path.join(os.path.dirname(__file__), 'graphs')
except:
    images_folder = os.path.join(os.getcwd(), 'images')
    simulations_folder = os.path.join(os.getcwd(), 'simulations')
    graphs_folder = os.path.join(os.getcwd(), 'graphs')
    
stages_file = os.path.join(simulations_folder, 'system_stages.json')
benchmark_systems_2025 = (
    'acetic_acid_simple',
    'acetic_acid_simple_ideal',
    'acetic_acid_complex',
    'acetic_acid_complex_ideal',
    'butanol_purification',
    'haber_bosch_process',
)
all_systems = {}
system_titles = {}
system_convergence_times = {}
system_tickmarks = {} # Key: closeup-bool, name-str
system_labels = {}
system_yticks = {}
units = set()
try:
    with open(stages_file) as f: system_stages = json.load(f)
except:
    system_stages = {}

def register(name, title, time, tickmarks, label, 
             yticks=None, 
             ideal_tickmarks=None, 
             closeup_ideal_tickmarks=None,
             closeup_nonideal_tickmarks=None,
             f=None,
             unit=False):
    if f is None: f = getattr(systems, 'create_system_' + name, None) or getattr(systems, 'create_' + name + '_system')
    if yticks is None: yticks = [(-10, -5, 0, 5), (-10, -5, 0, 5)]
    if name not in system_stages: 
        sys = f(None)
        system_stages[name] = len(sys.stages)
    create_system = f
    name_fs = [
        (name, f),
        (name + '_ideal', lambda *args, **kwargs: create_system(*args, ideal=True, **kwargs)),
    ]
    for i, f in name_fs:
        all_systems[i] = f
        system_titles[i] = title
        system_convergence_times[i] = time
        system_labels[i] = label
        system_yticks[i] = yticks
        if unit: units.add(i)
    if ideal_tickmarks is None: ideal_tickmarks = tickmarks
    if closeup_ideal_tickmarks is None: closeup_ideal_tickmarks = ideal_tickmarks
    if closeup_nonideal_tickmarks is None: closeup_nonideal_tickmarks = tickmarks
    system_tickmarks[False, name] = tickmarks
    system_tickmarks[False, name + '_ideal'] = ideal_tickmarks
    system_tickmarks[True, name] = closeup_nonideal_tickmarks
    system_tickmarks[True, name + '_ideal'] = closeup_ideal_tickmarks

def get_LLE_partition_coefficients(sys):
    partition_coefficients = {}
    with catch_warnings():
        filterwarnings('ignore')
        f_sys = all_systems[sys]
        bst.F.set_flowsheet(sys)
        po = f_sys('Sequential modular')
        po.set_tolerance(rmol=1e-6, mol=1e-6, subsystems=True, method='fixed-point', 
                         maxiter=200)
        po.simulate(design_and_cost=False)
        for i in po.units:
            if getattr(i, 'phases', None) == ('L', 'l'):
                if hasattr(i, 'stages'):
                    partition_coefficients[i.ID] = np.array([i.K for i in i.stages])
                else:
                    partition_coefficients[i.ID] = i.K
    return partition_coefficients

register(
    'acetic_acid_complex', 'Rigorous system',
    14, [0, 3, 6, 9, 12], 'AcOH\nindustrial\ndewatering', 
    [(-15, -10, -5, 0, 5), (-15, -10, -5, 0, 5)],
    ideal_tickmarks=[0, 2, 4, 6, 8],
    closeup_ideal_tickmarks=[0, 0.2, 0.4, 0.6, 0.8],
    closeup_nonideal_tickmarks=[0, 1, 2, 3, 4],
    # [(-5, -2.5, 0, 2.5, 5), (-8, -5, -2, 1, 4)],
)
register(
    'acetic_acid_simple', 'Subsystem',
    10, 
    [0, 2, 4, 6, 8], 
    'AcOH\npartial\ndewatering',
    [(-15, -10, -5, 0, 5, 10), (-15, -10, -5, 0, 5, 10)],
    ideal_tickmarks=[0, 1, 2, 3, 4, 5],
    closeup_ideal_tickmarks=[0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6],
    closeup_nonideal_tickmarks=[0, 0.3, 0.6, 0.9, 1.2, 1.5],
    # [(-15, -10, -5, 0, 5, 10), (-15, -10, -5, 0, 5, 10)],
)
register(
    'acetic_acid_complex_decoupled', 'Shortcut system',
    6, [0, 0.2, 0.4, 0.6, 0.8, 1],'AcOH\nshortcut\ndewatering',
    [(-15, -10, -5, 0, 5), (-15, -10, -5, 0, 5)],
    ideal_tickmarks=[0.1, 0.2, 0.3, 0.4],
)
# register(
#     'alcohol_narrow_flash', 'Alcohol flash narrow',
#     0.05, [0.01, 0.02, 0.03, 0.04, 0.05], 'Alcohol\nflash\nnarrow'
# )
# register(
#     'alcohol_wide_flash', 'Alcohol flash wide',
#     0.05, [0.01, 0.02, 0.03, 0.04, 0.05], 'Alcohol\nflash\nwide'
# )

register(
    'butanol_purification', 'Butanol purification',
    6, [0, 0.1, 0.2, 0.3, 0.4], 'BtOH\nseparation',
    [(-15, -10, -5, 0, 5), (-15, -10, -5, 0, 5)],
)
register(
    'ethanol_purification', 'Ethanol purification',
    5, [0, 0.03, 0.06, 0.09, 0.12], 'EtOH\nseparation',
    [(-15, -10, -5, 0, 5), (-15, -10, -5, 0, 5)],
)
# register(
#     'hydrocarbon_narrow_flash', 'Hydrocarbon flash narrow',
#     0.05, [0.01, 0.02, 0.03, 0.04, 0.05], 'Alkane\nflash\nnarrow'
# )
# register(
#     'hydrocarbon_wide_flash', 'Hydrocarbon flash wide',
#     0.1, [0.02, 0.04, 0.06, 0.08, 0.10], 'Alkane\nflash\nwide'
# )
register(
    'haber_bosch_process', 'Haber-Bosch',
    1, [0, 0.006, 0.012, 0.018, 0.024], 'Haber-Bosch\nammonia\nproduction',
    [[-10, -7.5, -5, -2.5, 0], [-10, -7.5, -5, -2.5, 0]],
    closeup_nonideal_tickmarks=[0, 0.005, 0.01, 0.015, 0.02],
)

register(
    'reactive_LA_MeOH_separation', 'Reactive lactic acid separation with methanol',
    50, [0, 4, 8, 12, 16], 'LA\nMeOH reactive\nseparation',
)

register(
    'reactive_LA_EtOH_separation', 'Reactive lactic acid separation with ethanol',
    20, [0, 2, 4, 6, 8], 'LA\nEtOH reactive\nseparation',
)

register(
    'stripper', 'Stripper',
    1, [0, 0.1, 0.2, 0.3, 0.4, 0.5], 'Stripper',
    [(-15, -10, -5, 0, 5), (-15, -10, -5, 0, 5)],
    unit=True
)

register(
    'flash', 'Flash',
    0.05, [0, 0.01, 0.02, 0.03, 0.04, 0.05], 'Flash',
    [(-15, -10, -5, 0, 5), (-15, -10, -5, 0, 5)],
    unit=True
)

os.makedirs(simulations_folder, exist_ok=True)
os.makedirs(images_folder, exist_ok=True)
os.makedirs(graphs_folder, exist_ok=True)
with open(stages_file, 'w') as file: json.dump(system_stages, file)

# %% Testing

def test_phenomena_based_LA_MeOH_separation(load=True, maxiter=200):
    """
    Simulate the reactive_LA_MeOH_separation system with the phenomena-based
    algorithm, starting from the results of 1 sequential modular run, and 
    return the system. The results of the sequential modular run are loaded 
    from an excel file: the streams of the system, and the point 
    (flow rates and temperatures of all stages), the specified duties, and 
    the conversions of each column. If `load` is False or the file is 
    missing, the sequential modular run is simulated and saved to the file.
    
    """
    file = os.path.join(simulations_folder, 'reactive_LA_MeOH_separation_sequential_modular_run.xlsx')
    bst.F.set_flowsheet('po')
    po = all_systems['reactive_LA_MeOH_separation']('Phenomena based')
    columns = [i for i in po.units if isinstance(i, bst.MultiStageEquilibrium)]
    IDs = po.streams[0].chemicals.IDs
    run_sequential_modular = bst.System.run_sequential_modular
    def first_run(system):
        # Only the first run of the system is replaced
        bst.System.run_sequential_modular = run_sequential_modular
        if load and os.path.exists(file):
            sheets = pd.read_excel(file, sheet_name=None, index_col=0)
            for stream, (ID, data) in zip(po.streams, sheets['streams'].iterrows()):
                assert stream.ID == ID, f'stream {stream.ID!r} does not match {ID!r} in {file}'
                stream.phase = data['phase']
                stream.T = data['T']
                stream.P = data['P']
                stream.imol[IDs] = data[list(IDs)].to_numpy(float)
            for column in columns:
                column.hot_start() # Sets up the stages
                data = sheets[column.ID]
                column._set_point(data.iloc[:, :-1].to_numpy(float))
                for stage, Q in zip(column.stages, data['Q']):
                    # Specified duties may be set by process specifications
                    if stage.specified_variable == 'Q': stage.Q = Q
                if column.stage_reactions:
                    column._conversion[:] = sheets[column.ID + ' conversion'].to_numpy(float)
                    column.conversion_homotopy = 1.
        else:
            run_sequential_modular(system)
            streams = pd.DataFrame(
                [[i.phase, i.T, i.P, *i.imol[IDs]] for i in po.streams],
                index=[i.ID for i in po.streams],
                columns=['phase', 'T', 'P', *IDs],
            )
            with pd.ExcelWriter(file) as writer:
                streams.to_excel(writer, sheet_name='streams')
                for column in columns:
                    # Flow rates of the vapor and the liquid of each stage 
                    # [kmol/h], its temperature [K], and its duty [kJ/h]
                    column_IDs = column.partitions[0].IDs
                    point = pd.DataFrame(
                        column._get_point(),
                        columns=[*[i + ' (vapor)' for i in column_IDs], 'T', *[i + ' (liquid)' for i in column_IDs]],
                    )
                    point['Q'] = [i.Q for i in column.stages]
                    point.to_excel(writer, sheet_name=column.ID)
                    if column.stage_reactions:
                        conversion = pd.DataFrame(column._conversion, columns=column_IDs)
                        conversion.to_excel(writer, sheet_name=column.ID + ' conversion')
    
    po.set_tolerance(rmol=1e-6, mol=1e-6, subsystems=True, method='fixed-point', maxiter=maxiter)
    time = bst.Timer()
    time.start()
    bst.System.run_sequential_modular = first_run
    try:
        with catch_warnings():
            filterwarnings('ignore')
            po.simulate(design_and_cost=False)
    finally:
        bst.System.run_sequential_modular = run_sequential_modular
    print(f'Phenomena based: {po._iter} iterations, {time.measure():.1f} s, '
          f'material error {po._mol_error:.2e} kmol/h (relative {po._rmol_error:.2e})')
    return po

def test_convergence(systems=None, algs=None, maxiter=None):
    if systems is None: systems = list(all_systems)
    elif isinstance(systems, str): systems = [systems]
    outs = []
    if algs is None: algs = ('po', 'sm')
    names = {
        'po': 'Phenomena based',
        'pm': 'phenomena modular',
        'sm': 'sequential modular',
    }
    with catch_warnings():
        filterwarnings('ignore')
        time = bst.Timer()
        for sys in systems:
            f_sys = all_systems[sys]
            new = []
            print(sys)
            for alg in algs:
                name = names[alg]
                bst.F.set_flowsheet(alg)
                po = f_sys(name)
                po.track_convergence()
                if alg == 'po':
                    maxiter = 500
                else:
                    maxiter = 100
                po.set_tolerance(rmol=1e-6, mol=1e-6, subsystems=True, method='fixed-point', 
                                 maxiter=maxiter if maxiter is None else maxiter)
                time.start()
                po.simulate(design_and_cost=False)
                print(f'- {name.capitalize()}', time.measure())
                po.show()
                new.append(po)
            outs.append(new)
            left, right = new
            for s_sm, s_dp in zip(left.streams, right.streams):
                # assert s_sm.node_tag == s_dp.node_tag
                actual = s_sm.mol
                value = s_dp.mol
                try:
                    assert_allclose(actual, value, rtol=0.01, atol=0.01)
                except:
                    if s_sm.source:
                        print(f'- Multiple steady stages for {s_sm}, {s_sm.source}-{s_sm.source.outs.index(s_sm)}: L-{actual} R-{value}')
                    else:
                        print(f'- Multiple steady stages for {s_sm}, {s_sm.sink.ins.index(s_sm)}-{s_sm.sink}: L-{actual} R-{value}')
    return outs

# %% Stream tables and specifications

# def save_stream_tables_and_specifications(systems=None):
#     if systems is None: systems = list(all_systems)
#     for sys in systems:
#         po = Tracker(sys, 'Phenomena based')
#         for i in range(50): po.run()
#         with po.system.stage_configuration() as conf:
#             for i in conf.streams:
#                 if i.ID == '': i.ID = ''
#         name = system_labels[sys].replace('\n', ' ')
#         file_name = f'{name}.xlsx'
#         file = os.path.join(simulations_folder, file_name)
#         po.system.save_report(
#             file=file,
#             sheets={
#                 'Flowsheet',
#                 'Stream table',
#                 'Specifications',
#                 'Reactions',
#             },
#             stage=True,
#         )


# %% Convergence time

def convergence_time(sm, po):
    ysm = np.array(sm)
    ypo = np.array(po)
    cutoff = ysm.min() + 1
    sm_index = sum(ysm > cutoff)
    po_index = sum(ypo > cutoff)
    return sm['Time'][sm_index], po['Time'][po_index]


# %% Graph-theoretic representation of convergence

def get_phenomegraph(
        system=None, algorithm=None, load=True, save=True,
        simulate=True, bipartite=True, new_graph=False, mock=True,
        convergence_rate=25,
    ):
    bst.MultiStageEquilibrium.max_attempts = 0 # For consistent tracking
    if system is None: system = 'acetic_acid_simple'
    if algorithm is None: algorithm = 'Phenomena based'
    alg = algorithm.replace(' ', '_').replace('-', '_')
    file = os.path.join(graphs_folder, f"{system}_{alg}")
    if not bipartite: file += '_monopartite'
    if not simulate: file += '_nosim'
    if new_graph:
        dotfile = None
    else:
        dotfile = tmo.DotFile(os.path.join(graphs_folder, system))
    if load:
        try:
            with open(file, 'rb') as f: phenomena_graph = pickle.load(f)
        except Exception as e:
            print(e)
            return get_phenomegraph(
                system=system, algorithm=algorithm,
                load=False, save=save, bipartite=bipartite,
                new_graph=new_graph, simulate=simulate,
            )
    else:
        bst.F.clear()
        sys = all_systems[system](algorithm)
        if mock:
            sys.mock_convergence(convergence_rate=convergence_rate)
        else:
            sys.set_tolerance(
                mol=1e-2,
                rmol=1e-2,
                maxiter=500,
                method='fixed-point',
                subsystems=True,
            )
            if simulate:
                sys.track_convergence(
                    True, 
                )
                sys.simulate()
        phenomena_graph = sys.get_phenomegraph(
            dotfile=dotfile, bipartite=bipartite,
        )
        if save:
            sys.track_convergence(False)
            with open(file, 'wb') as f: pickle.dump(phenomena_graph, f)
    return phenomena_graph

def create_graph_direct(system=None):
    if system is None: system = 'acetic_acid_simple'
    algorithm = 'Phenomena based'
    header = system
    graph = get_phenomegraph(system, algorithm=algorithm, simulate=False, new_graph=False)
    file = os.path.join(graphs_folder, f"{header}_graph.png")
    graph.write(file, pydot=False)
    
def create_graphs(system=None, bipartite=True, algorithms=None):
    if system is None: system = 'acetic_acid_simple'
    if algorithms is None: 
        if system in units:
            algorithms = ('Phenomena based',)
        else:
            algorithms = ('sequential modular', 'Phenomena based')
    elif isinstance(algorithms, str): algorithms = [algorithms]
    header = system
    if not bipartite: header += '_monopartite'
    first = True
    for algorithm in algorithms:
        graph = get_phenomegraph(system, algorithm=algorithm, simulate=False, new_graph=False)
        if first:
            file = os.path.join(graphs_folder, f"{header}_graph.png")
            graph.write(file)
        for subgraph in graph.subgraphs:
            _, name = subgraph.name.split('.')
            file = os.path.join(graphs_folder, f"{header}_subgraph_{name}.png")
            subgraph.write(file)
        
def create_convergence_plot(
        system=None, algorithm=None, load=True, save=True,
    ):
    if system is None: system = 'acetic_acid_simple'
    if algorithm is None: algorithm = 'Phenomena based'
    alg = algorithm.replace(' ', '_').replace('-', '_')
    phenomena_graph = get_phenomegraph(
        system=system, algorithm=algorithm, 
        load=load, save=save, 
    )
    file = os.path.join(graphs_folder, f"{system}_{alg}")
    return phenomena_graph.plot_convergence_profile(file=file)

def create_graph_theoretic_convergence_gif(
        system=None, algorithm=None, load=True, save=True, 
        fps=3, new_graph=False, mock=True, convergence_rate=25,
    ):
    if system is None: system = 'acetic_acid_simple'
    if algorithm is None: algorithm = 'Phenomena based'
    alg = algorithm.replace(' ', '_').replace('-', '_')
    bipartite_graph = get_phenomegraph(
        system=system, algorithm=algorithm, new_graph=new_graph,
        load=load, save=True, bipartite=True, mock=mock, convergence_rate=convergence_rate,
    )
    aggregated_graph = get_phenomegraph(
        system=system, algorithm=algorithm, new_graph=new_graph,
        load=load, save=save, bipartite=False, mock=mock, convergence_rate=convergence_rate,
    )
    reference = {eq.name: n for n, nodes in enumerate(aggregated_graph.phenomenodes) for eq in nodes.equations}
    file = os.path.join(graphs_folder, f"{system}_{alg}_graph")
    
    bipartite_graph.convergence_gif(
        time=aggregated_graph.time,
        profiles=aggregated_graph.profiles,
        reference=reference,
        file=file, fps=fps, 
    )
    for i, pg in enumerate(bipartite_graph.subgraphs):
        pg.convergence_gif(file=f'{file}_{i}', fps=fps, 
                           profiles=aggregated_graph.profiles,
                           time=aggregated_graph.time,
                           reference=reference)
    
def create_convergence_gif(
        system=None, algorithm=None, load=False, 
        fps=3, new_graph=False,
        mock=True, convergence_rate=25,
    ):
    plt.style.use('dark_background')
    plt.rcParams.update({
        "figure.facecolor":  (0.0, 0.0, 0.0, 0),  # red   with alpha = 30%
        "axes.facecolor":    (0.0, 0.0, 0.0, 1),  # green with alpha = 50%
        "savefig.facecolor": (0.0, 0.0, 0.0, 0),  # blue  with alpha = 20%
    })
    fs = 9
    bst.set_font(fs)
    n_rows = 1
    n_cols = 1
    bst.set_figure_size(aspect_ratio=1.1 / n_cols, width='half')
    fig, ax = plt.subplots(n_rows, n_cols)
    profiles = get_variable_profiles(system, algorithm, number=100, load=load, mock=True, convergence_rate=convergence_rate)
    time = profiles['time']
    time = time - time[0] 
    categories = [i for i in profiles.keys() if i != 'time']
    yticks = [0, 20, 40, 60, 80, 100]
    vline, = plt.plot([0, 0], [0, 102], color='#E7E6E6')
    for category in categories:
        y = profiles[category]
        y -= y.min()
        y *= 100 / y.max()
        color = phenomena_colors[category.split('_')[0]]
        plt.sca(ax)
        plt.step(time, y, '-', color=color, lw=2, where='post', alpha=1)
        # plt.step(time, y, lw=0, marker='.', color=color, markersize=1, where='post')
    plt.xlim(time[0], time[-1])
    plt.ylim(yticks[0], yticks[-1] + 2)
    ax.xaxis.set_major_locator(ticker.MaxNLocator(4, integer=True))
    plt.ylabel('MSE [%]')
    plt.xlabel('Iteration')
    bst.utils.style_axis(
        ax, yticks=yticks, 
    )
    left = 0.1
    top = 0.85
    if n_rows == 2:
        left = 0.25
        bottom = 0.1
    elif n_rows == 1:
        bottom = 0.15
        if n_cols == 1:
            left = 0.25
            top = 0.90
            bottom = 0.2
    else:
        bottom = 0.08
    plt.subplots_adjust(right=0.96, left=left, bottom=bottom, top=top, hspace=0, wspace=0)
    N_frames = max(5 * len(time), 200)
    scale = len(time) / N_frames
    def update(frame):
        x = frame * scale
        vline.set_data([x, x], [0, 102])
        return (vline,)
    
    fps /= scale
    ani = animation.FuncAnimation(
        fig=fig, 
        func=update, 
        frames=N_frames, 
        interval=fps,
    )
    plt.show()
    file = os.path.join(images_folder, f"{system}_{algorithm}")
    duration = [1000 / fps] * N_frames
    duration[-1] += 5000 
    print(sum(duration) / 1000)
    writter = animation.PillowWriter(fps=fps)
    writter.dpi = 300
    def finish():
        writter._frames[0].save(
            writter.outfile, format='GIF', save_all=True, append_images=writter._frames[1:],
            duration=duration, loop=1, optimize=False,
        )
    writter.finish = finish
    ani.save(
        filename=file + '.gif', 
        writer=writter, 
    )
    return ani
    
    
    # for i in ('svg', 'png'):
    #     name = f'profile.{i}'
    #     file = os.path.join(images_folder, name)
    #     plt.savefig(file, dpi=900, transparent=True)
    # for i in ('svg', 'png'):
    #     system_names = '_'.join(systems)
    #     name = f'{system_names}_profile.{i}'
    #     file = os.path.join(images_folder, name)
    #     plt.savefig(file, dpi=900, transparent=True)


# %% Profiling and benchmarking utilities

categories = (
    'material', 'energy', 'vle', 'lle',
    'reaction', 'compression', 'shortcut'
)

def create_tracked_system(name, algorithm, time=None):
    bst.F.set_flowsheet('temp', new=True)
    sys = all_systems[name](algorithm)
    sys._setup_units()
    sys.track_convergence()
    sys.set_tolerance(
        maxtime=time or system_convergence_times[name], 
        method='fixed-point',
        mol=0, rmol=0,
        T=0, rT=0,
        maxiter=int(1e16),
    )
    return sys
    
def get_steady_state(name, load=True):
    file_name = f"{name}_sequential modular_0"
    file = os.path.join(simulations_folder, file_name)
    bst.F.clear()
    if load:
        try:
            with open(file, 'rb') as f: 
                time, variable_profiles = pickle.load(f)
        except: 
            return get_steady_state(name, False)
    else:
        sys = create_tracked_system(name, 'sequential modular') 
        sys.simulate(design_and_cost=False)
        sys.assert_tracking_ok()
        sys.flowsheet.clear()
        results = time, variable_profiles = sys.get_variable_profiles()
        with open(file, 'wb') as f: pickle.dump(results, f)
    steady_state = variable_profiles.iloc[-1]
    return steady_state

def split_camel(name):
    if name.isupper():
        return name
    else:
        return re.sub(r'(?<=[a-z])(?=[A-Z])', ' ', name).capitalize()

def parse_index(index, dct):
    index, chemical = index
    index, variable = index.rsplit('.', 1)
    if variable == 'Phi': 
        variable = 'Phase ratio'
        units = '-'
    elif variable == 'F': 
        variable = 'Flow rate'
        units = 'kmol/hr'
    elif variable == 'T':
        variable = 'Temperature'
        units = 'K'
    elif variable == 'K':
        variable = 'Partition coefficient'
        units = '-'
    elif variable == 'S':
        variable = 'Separation factor'
        units = '-'
    elif variable == 'R':
        variable = 'Reaction rate'
        units = 'kmol/hr'
    elif variable == 'Q':
        variable = 'Heat'
        units = 'kJ/hr'
    else:
        raise RuntimeError(f'unknown variable {variable!r}')
    if '.outs[' in index or '.ins[' in index:
        stage, _ = index.rsplit('.', 1)
        stream = eval(index, dct)
        obj = eval(stage, dct)
        if stream in obj.ins:
            stage = None
            index = '-'
            stream = stream.ID.replace('_', ' ').capitalize() + ' stream'
        elif hasattr(obj, 'phases') and stream in obj.outs:
            top, bottom = obj.phases
            ind = obj.outs.index(stream)
            if ind == 0:
                if top == 'g':
                    stream = 'Vapor'
                elif top == 'L':
                    stream = 'Extract'
                else:
                    raise Exception('phases do not match')
            elif ind == 1:
                if top == 'g':
                    stream = 'Liquid'
                elif top == 'L':
                    stream = 'Raffinate'
                else:
                    raise Exception('phases do not match')
            elif ind in (2, 3):
                if top =='g':
                    if stream.phase == 'g':
                        stream = 'Vapor sidedraw'
                    else:
                        stream = 'Liquid sidedraw'
                elif top == 'L':
                    if stream.phase == 'L':
                        stream = 'Extract sidedraw'
                    else:
                        stream = 'Raffinate sidedraw'
                else:
                    raise Exception('phases do not match')
            else:
                raise Exception(f"index {ind!r} not implemented")
            index = stage
        elif stream in obj.outs:
            if len(obj.outs) == 1:
                stream = 'Effluent'
            elif isinstance(obj, bst.Distillation):
                ind = obj.outs.index(stream)
                if ind == 0:
                    stream = 'Distillate'
                elif ind == 1:
                    stream = 'Bottoms product'
                else:
                    raise Exception(f'unexpected index {ind!r} for distillation product')
            index = stage
        else:
            breakpoint()
    else:
        stream = None
    if '.stages[' in index:
        unit, stage = index.split('.stages[')
        stage = int(stage[:-1]) + 1
    else:
        stage = '-'
        unit = index
    unit = unit.replace('_', ' ').capitalize()
    chemical = split_camel(chemical)
    if stream:
        variable = variable.lower()
        variable = f'{stream} {variable}'
    else:
        variable = variable.capitalize()
    return unit, stage, variable, chemical, units

def steady_state_variables_table(name):
    ss = get_steady_state(name)
    sys = create_tracked_system(name, 'sequential modular') 
    dct = sys.flowsheet.to_dict()
    ss.index = pd.MultiIndex.from_tuples(
        [parse_index(i, dct) for i in ss.index],
        names=['Unit operation', 'Stage #', 'Variable', 'Chemical', 'Units'],
    )
    ss.name = 'Values'
    ss = ss.sort_index()
    return ss.to_frame()

def variable_convergence_table(name, alg='sequential modular'):
    time, profiles = get_variable_profiles(name, alg, error=False)
    time[:] -= time[0]
    sys = create_tracked_system(name, 'sequential modular') 
    dct = sys.flowsheet.to_dict()
    profiles.columns = pd.MultiIndex.from_tuples(
        [parse_index(i, dct) for i in profiles.columns],
        names=['Unit operation', 'Stage #', 'Variable', 'Chemical', 'Units'],
    )
    profiles = profiles.sort_index(axis=1)
    profiles.index = time
    profiles.index.name = 'Time [s]'
    ub = system_tickmarks[False, name][-1]
    for n, t in enumerate(time):
        if t > ub: break
    return profiles.iloc[:n]

def get_specifications(unit):
    specifications = []
    unit_name = unit.ID.replace('_', ' ').capitalize()
    def add(value, variable, chemical='-', units=None, n=None):
        vlow = variable.lower()
        if 'heat' in vlow: units = 'kJ/hr'
        elif 'temperature' in vlow: units = 'K'
        elif 'flow rate' in vlow: units = 'kmol/hr'
        elif 'pressure' in vlow: units = 'Pa'
        else: units = '-'
        if n is None:
            n = '-'
        else:
            n += 1
        specifications.append(
            ((unit_name, n, variable, chemical, units), value)
        )
    
    if isinstance(unit, bst.MultiStageEquilibrium):
        if unit.phases == ('g', 'l'):
            for n, stage in enumerate(unit.stages):
                if stage.T_specification is not None:
                    add(stage.T, 'Temperature', n=n)
                elif stage.B_specification is not None:
                    add(stage.B, 'Phase ratio', n=n)
                elif stage.Q is not None:
                    add(stage.Q, 'Heat', n=n)
                if stage.top_split:
                    add(stage.top_split, 'Vapor side draw fraction', n=n)
                if stage.bottom_split:
                    add(stage.bottom_split, 'Liquid side draw fraction', n=n)
        elif unit.phases == ('L', 'l'):
            if unit.partition_data:
                partition_data = unit.partition_data
                IDs = partition_data['IDs']
                Ks = partition_data['K']
                for n, K in enumerate(Ks):
                    for ID, k in zip(IDs, K):
                        ID = split_camel(ID)
                        add(k, 'Partition coefficient', ID, n=n)
            for n in range(unit.N_stages):
                add(0, 'Heat', n=n)
        else:
            raise NotImplementedError
    elif isinstance(unit, bst.Distillation):
        LK, HK = [split_camel(i) for i in unit.LHK]
        if unit.product_specification_format == 'Recovery':
            add(unit.Lr, 'Light key recovery', LK)
            add(unit.Hr, 'Heavy key recovery', HK)
        elif unit.product_specification_format == 'Composition':
            add(unit.y_top, 'Distillate light key mol fraction', LK)
            add(1 - unit.x_bot, 'Bottoms product heavy key mol fraction', HK)
        else:
            raise RuntimeError(f"unexpected product specification format {unit.product_specification_format!r}")
    elif isinstance(unit, bst.StageEquilibrium):
        if unit.phases == ('g', 'l'):
            if unit.T_specification is not None:
                add(unit.T, 'Temperature')
            elif unit.B_specification is not None:
                add(unit.B, 'Phase ratio')
            elif unit.Q is not None:
                add(unit.Q, 'Heat')
            if unit.top_split:
                add(unit.top_split, 'Vapor side draw fraction')
            if unit.bottom_split:
                add(unit.top_split, 'Liquid side draw fraction')
        elif unit.phases == ('L', 'l'):
            if unit.partition.partition_data:
                partition_data = unit.partition.partition_data
                IDs = partition_data['IDs']
                Ks = partition_data['K']
                for ID, K in zip(IDs, Ks):
                    ID = split_camel(ID)
                    add(K, 'Partition coefficient', ID)
            add(0, 'Heat')
            if unit.top_split:
                add(unit.top_split, 'Extract side draw fraction')
            if unit.bottom_split:
                add(unit.top_split, 'Raffinate side draw fraction')
        else:
            raise NotImplementedError
    elif isinstance(unit, bst.SinglePhaseStage):
        if unit.T is not None:
            add(unit.T, 'Temperature')
        elif unit.Q is not None:
            add(unit.Q, 'Heat')
    elif isinstance(unit, bst.ReactivePhaseStage):
        if unit.T is not None:
            add(unit.T, 'Temperature')
        elif unit.Q is not None:
            add(unit.Q, 'Heat')
        add(unit.reaction.X, 'Conversion', split_camel(unit.reaction.reactant))
    elif isinstance(unit, bst.Mixer):
        add(0, 'Heat')
    elif isinstance(unit, bst.Splitter):
        add(unit.split[0], 'Splitting fraction')
    add(unit.outs[0].P, 'Pressure')
    return specifications

def specifications_table(name):
    sys = create_tracked_system(name, 'sequential modular')
    for i in sys.path:
        i._setup()
        i.run() # Necessary to update pressures
    specifications = sum([get_specifications(i) for i in sys.units], [])
    index, values = zip(*specifications)
    return pd.DataFrame(
        values,
        index=pd.MultiIndex.from_tuples(index, names=('Unit operation', 'Stage #', 'Variable', 'Chemical', 'Units')),
        columns=['Value'],
    ).sort_index()

def save_all_system_reports():
    for i in benchmark_systems_2025: system_report(i)

def system_report(name):
    file = os.path.join(simulations_folder, f'{name}_profiles.xlsx')
    writer = pd.ExcelWriter(file)
    sys = create_tracked_system(name, 'sequential modular') 
    for i in sys.streams: i.mol[:] = 1 # Work around so streams do not appear empty.
    for i in sys.units:
        i.ID = i.ID.capitalize().replace('_', ' ')
        i.line = ''
    try:
        with bst.preferences.temporary() as p:
            p.reset()
            p.light_mode()
            sys.diagram(file='flowsheet', dpi='300', format='png')
    except:
        diagram_completed = False
        warn(RuntimeWarning('failed to generate diagram through graphviz'), stacklevel=2)
    else:
        import PIL.Image
        try:
            # Assume openpyxl is used
            worksheet = writer.book.create_sheet('Flowsheet')
            flowsheet = openpyxl.drawing.image.Image('flowsheet.png')
            worksheet.add_image(flowsheet, anchor='A1')
        except PIL.Image.DecompressionBombError:
            PIL.Image.MAX_IMAGE_PIXELS = int(1e9)
            flowsheet = openpyxl.drawing.image.Image('flowsheet.png')
            worksheet.add_image(flowsheet, anchor='A1')
        except:
            # Assume xlsx writer is used
            try:
                worksheet = writer.book.add_worksheet('Flowsheet')
            except:
                warn("problem in saving flowsheet; please submit issue to BioSTEAM with"
                     "your current version of openpyxl and xlsx writer", RuntimeWarning)
            worksheet.insert_image('A1', 'flowsheet.png')
        diagram_completed = True
    bst.report.tables_to_excel(
        [specifications_table(name)], 
        writer, 'Specifications',
    )
    bst.report.tables_to_excel(
        [steady_state_variables_table(name)], 
        writer, 'Steady state results',
    )
    algorithms = (
        'phenomena based', 
        'phenomena modular', 
        'sequential modular'
    )
    for alg in algorithms:
        bst.report.tables_to_excel(
            [variable_convergence_table(name, alg)], 
            writer, alg.capitalize(),
        )
    writer.close()
    if diagram_completed: os.remove("flowsheet.png")

def plot_oscillating_variables(name, algorithm, time=None): 
    bst.F.clear()
    sys = create_tracked_system(name, algorithm, time) 
    sys._setup()
    sys.converge()
    sys.assert_tracking_ok()
    sys.flowsheet.clear()
    time, variable_profiles = sys.get_variable_profiles(time=True)
    variable_profiles.index = time
    oscillating_columns = []
    past_names = set()
    for eq in sys.equation_nodes: 
        names = [i.name for i in eq.outputs]
        eq_name = eq.name
        if 'phenomena' not in eq_name: continue
        for name in names:
            if name in past_names: continue
            e = variable_profiles[name]
            def add(name, e):
                mean = e.mean()
                e0 = e.iloc[0]
                N = len(e)
                crossed_mean = 0
                for i in range(1, N-1):
                    e1 = e.iloc[i]
                    crossed_mean += (
                        e1 >= mean and e0 < mean 
                        or
                        e1 <= mean and e0 > mean 
                    )
                    e1 = e0
                if crossed_mean > 5:
                    oscillating_columns.append([name, e])
            if e.ndim == 2: 
                for subname in e:
                    add([name, subname], e[subname])
            else:
                add(name, e)
        past_names.update(names)
    for name, e in oscillating_columns:
        plt.figure()
        e.plot.line()
        plt.ylabel(name)
    # oscillating_profiles = variable_profiles[oscillating_columns]
    # oscillating_profiles.index = time
    # oscillating_profiles.plot.line()
    return oscillating_columns

def get_variable_profiles(
        name, algorithm, 
        number=0, load=True, mock=False, convergence_rate=None,
        grouped_error=True, error=True,
    ): 
    file_name = f"{name}_{algorithm}_{number}"
    file = os.path.join(simulations_folder, file_name)
    bst.F.clear()
    if not mock and load:
        try:
            with open(file, 'rb') as f: time, variable_profiles = pickle.load(f)
            sys = all_systems[name](algorithm)
            sys._setup_units()
            sys.flowsheet.clear()
            sys.track_convergence()
        except:
            return get_variable_profiles(
                name, algorithm, number, False, mock, convergence_rate,
                grouped_error, error
            )
    else:
        if mock:
            sys = all_systems[name](algorithm)
            sys.mock_convergence(convergence_rate=convergence_rate or 20)
            sys.flowsheet.clear()
        else:
            sys = create_tracked_system(name, algorithm) 
            sys.simulate(design_and_cost=False)
            sys.assert_tracking_ok()
            sys.flowsheet.clear()
        results = time, variable_profiles = sys.get_variable_profiles()
        with open(file, 'wb') as f: pickle.dump(results, f)
    if not grouped_error: return time, variable_profiles
    if mock:
        errors = variable_profiles.copy()
    else:
        steady_state = variable_profiles.iloc[-1] # Each algorithm is compared to its own solution
        steady_state = steady_state.clip(upper=1e6, lower=1e-6)
        variable_profiles = variable_profiles.clip(upper=1e6, lower=1e-6)
        errors = variable_profiles - steady_state
        # breakpoint()
        # ms = [i for i in errors if 'U1' in i[0] and 'Phi' in i[0]]
        # print(errors[ms].sum())
    if not error:
        return time, variable_profiles
    profiles = {}
    past_names = set()
    for eq in sys.equation_nodes: 
        names = [i.name for i in eq.tracked_outputs]
        eq_name = eq.name
        for name in names:
            if name in past_names: continue
            e = errors[name].values
            if e.ndim == 2: e = e.sum(axis=1)
            squared_error = e * e # squared error
            for category in categories:
                if category in eq_name: break
            else:
                category = 'vle_phenomena' # Just assume distillation is vle related
            if category in profiles:
                profiles[category].append(squared_error)
            else:
                profiles[category] = [squared_error]
        past_names.update(names)
    for key, lst in profiles.items(): profiles[key] = sum(lst) / len(lst)
    profiles['time'] = time
    return profiles

# %%  Profile plot

def dct_mean_profile(dcts: list[dict], categories):
    size = np.min([len(i['time']) for i in dcts])
    t = np.array([i['time'][:size] for i in dcts]).mean(axis=0)
    names = [i for i in categories if i in dcts[0]]
    mean = {i: np.array([dct[i][:size] for dct in dcts]).mean(axis=0) for i in names}
    mean['time'] = t
    for i in names:
        values = mean[i]
        mask = np.isnan(values)
        values[mask] = values[~mask].max() # Maximum error
        values[values < 1e-15] = 1e-15
        values[:] = np.log10(values)
    return mean

def dct_mean_std(dcts: list[dict], keys: list[str]):
    n = len(dcts)
    values = {i: np.zeros(n) for i in keys}
    for i, dct in enumerate(dcts):
        for key in keys: values[key][i] = dct[key]
    return {i: (values[i].mean(), values[i].std()) for i in keys}

def plot_profile(
        systems=None, algorithms=None, N=1, load=True, save=True, dark=True,
        closeup=False, fs=None, width=None, aspect_ratio=None, label=True,
        relaxation=False,
    ):
    if relaxation:
        bst.PhasePartition.B_relaxation_factor = 0.8
    else:
        bst.PhasePartition.B_relaxation_factor = 0
    if dark: 
        plt.style.use('dark_background')
        plt.rcParams.update({
            "figure.facecolor":  (0.0, 0.0, 0.0, 0),  # red   with alpha = 30%
            "axes.facecolor":    (0.0, 0.0, 0.0, 1),  # green with alpha = 50%
            "savefig.facecolor": (0.0, 0.0, 0.0, 0),  # blue  with alpha = 20%
        })
    if algorithms is None: algorithms = ('phenomena based', 'sequential modular')
    if isinstance(systems, str): systems = [systems]
    if systems is None: systems = list(all_systems)
    if fs is None: fs = 10
    bst.set_font(fs)
    n_rows = len(algorithms)
    n_cols = len(systems)
    if width is None: width = 'full' if n_cols > 1 else 'half'
    if aspect_ratio is None: aspect_ratio = 0.325 * n_rows if n_rows > 1 else 0.65
    bst.set_figure_size(aspect_ratio=aspect_ratio, width=width)
    fig, all_axes = plt.subplots(n_rows, n_cols)
    all_axes = np.reshape(np.array(all_axes), [n_rows, n_cols])
    for m, sys in enumerate(systems):
        time = system_convergence_times[sys]
        axes = all_axes[:, m]
        profiles = {
            alg: [get_variable_profiles(sys, alg, i, load=load) for i in range(N)]
            for alg in algorithms
        }
        mean_profiles = {i: dct_mean_profile(j, categories) for i, j in profiles.items()}
        for dct in mean_profiles.values():
            time = dct['time']
            time[:] -= time[0]
        # yticks_list = system_yticks[sys]
        for n, (alg, mean_profile) in enumerate(mean_profiles.items()):
            ax = axes[n]
            plt.sca(ax)
            xticks = system_tickmarks[closeup, sys]
            for category in categories:
                # if alg == 'sequential modular' and category == 'lle': breakpoint()
                if category not in mean_profile: continue
                y = np.array(mean_profile[category])
                # y = gaussian_filter(y, 0.2)
                t = np.array(mean_profile['time'])
                c = phenomena_colors[category.split('_')[0]]
                # print(alg, category)
                # print(y)
                if alg == 'Phenomena based' and sys == 'acetic_acid_complex':
                    time_, variable_profiles = get_variable_profiles(
                        'acetic_acid_complex', 'Phenomena based',
                        grouped_error=False,
                    )
                    single_phase = variable_profiles['settler.K', 'Water'] == 1
                    time_[:] -= time_[0]
                    time_ = time_[single_phase]
                    for i in time_: plt.axvline(i, c='darkgray', lw=0.01)
                plt.step(t, y, '-', color=c, lw=1, alpha=1, where='post')
            
            yticklabels = m == 0
            # yticks = yticks_list[n]
            yticks = [-12, -6, 0, 6, 12]
            if yticklabels: yticklabels = [str(i) for i in yticks]
            # if yticklabels: yticklabels = [r'$\mathrm{10}^{' f'{i}' '}$' for i in yticks]
            xticklabels = xtick0 = n == n_rows-1
            xtickf = True
            ytick0 = n == n_rows-1
            ytickf = n == 0
            plt.xlim(0, xticks[-1])
            plt.ylim(yticks[0], yticks[-1])
            # if m == 0: plt.ylabel(f'{alg}\nlog$_{{10}}$ error')
            bst.utils.style_axis(
                ax, xticks=xticks, yticks=yticks, 
                xtick0=xtick0, xtickf=xtickf, ytick0=ytick0, ytickf=ytickf,
                xticklabels=xticklabels,
                yticklabels=yticklabels,
            )
    if label:
        for axis in all_axes[-1]:
            plt.sca(axis)
            plt.xlabel('Time [s]')
        if n_rows == 3:
            central_axis = all_axes[1, 0]
            plt.sca(central_axis)
            plt.ylabel('log$_{10}$Error')
        else:
            for axis in all_axes[:, 0]:
                plt.sca(axis)
                plt.ylabel('log$_{10}$Error')
    left = 0.2
    top = 0.85
    if n_rows == 2:
        left = 0.25
        bottom = 0.1
    elif n_rows == 1:
        bottom = 0.15
        if n_cols == 1:
            left = 0.25
            top = 0.90
            bottom = 0.2
    else:
        bottom = 0.15
    plt.subplots_adjust(right=0.96, left=left, bottom=bottom, top=top, hspace=0, wspace=0.1)
    if relaxation:
        relax = '_relax'
    else:
        relax = ''
    for i in ('svg', 'png'):
        name = f'profile{relax}.{i}'
        file = os.path.join(images_folder, name)
        plt.savefig(file, dpi=900, transparent=True)
    for i in ('svg', 'png'):
        system_names = '_'.join(systems)
        name = f'{system_names}_profile{relax}.{i}'
        file = os.path.join(images_folder, name)
        plt.savefig(file, dpi=900, transparent=True)
    # return fig, all_axes, sms, pos
