# -*- coding: utf-8 -*-
"""
Recovery of lactic acid by reactive distillation with methanol: an
esterification column, a hydrolysis column, and a methanol recovery column
with methanol recycle. Conditions are from the methanol system in:

Su, C.-Y.; Yu, C.-C.; Chien, I.-L.; Ward, J. D. Plant-Wide Economic Comparison
of Lactic Acid Recovery Processes by Reactive Distillation with Different
Alcohols. Ind. Eng. Chem. Res. 2013, 52, 11070-11083.

The system is simplified: mixing energies are ideal, lactic acid does not
oligomerize, and the hydrolysis column has 60 stages (89 in the paper) with
the same total catalyst. The pump between the esterification and hydrolysis
columns is not included. Stage 0 is the condenser and the last stage is the
reboiler.

"""
import biosteam as bst
import thermosteam as tmo
import numpy as np
from math import exp, pi
from thermosteam.constants import R
from thermosteam.equilibrium import UNIFAC2ActivityCoefficients, IdealActivityCoefficients

__all__ = (
    'create_reactive_LA_separation_system',
)

atm = 101325. # Pa
lactic_acid_feed = dict(LacticAcid=4.174, Water=5.460, SuccinicAcid=0.531) # kmol / hr
lactic_acid_feed_mass = 537.05 # kg / hr
hydrolysis_water = 14. # kmol / hr
hydrolysis_feed_mass = 1257.9 # kg / hr; ester and water feeds

# Specifications per kg of feed
methanol_per_feed = 16.695 / lactic_acid_feed_mass # kmol methanol / kg lactic acid feed
hydrolysis_reboiler_duty = 520.453 * 3600 / hydrolysis_feed_mass # kJ / kg feed

esterification_reflux = 0.14
esterification_reboiler_temperature = 157.5 + 273.15 # K
hydrolysis_reflux = 0.35
hydrolysis_stages = 60
recovery_reflux = 1.0
recovery_bottoms_to_feed = 16.958 / 33.631

# Constant catalyst mass on each reactive tray [kg]: half of the liquid
# holdup at a weir height of 4 in. with a catalyst density of 770 kg / m3
weir_height = 0.1016 # m
esterification_catalyst = 0.5 * (pi / 4 * 0.601**2 * weir_height) * 770
hydrolysis_catalyst = 0.5 * (pi / 4 * 0.413**2 * weir_height) * 770 * 87 / (hydrolysis_stages - 2)

def create_reaction(catalyst_mass, hydrolysis=False):
    # Kinetics from Table 1 of the paper in kmol / (kg-catalyst s);
    # rates are returned in kmol / hr of the reactant.
    chemicals = bst.settings.chemicals
    Gamma = bst.settings.get_thermo().Gamma(chemicals)
    Water, Methanol, LacticAcid, MethylLactate = chemicals.indices(
        ['Water', 'Methanol', 'LacticAcid', 'MethylLactate']
    )
    capacity = 3600 * catalyst_mass # kg-catalyst s / hr

    def esterification(stream):
        # Lactic acid + methanol <-> methyl lactate + water, by activity
        F_mol = stream.F_mol
        if not F_mol: return 0. # Without liquid, there is no reaction
        T = stream.T
        x = stream.mol.to_array() / F_mol
        a = Gamma(x, T) * x
        kf = 2.98e4 * exp(-51300 / (R * T))
        kr = 2.74e2 * exp(-47200 / (R * T))
        return capacity * (kf * a[LacticAcid] * a[Methanol] - kr * a[MethylLactate] * a[Water])

    if hydrolysis:
        return bst.Reaction(
            'MethylLactate + Water -> LacticAcid + Methanol',
            reactant='MethylLactate', rate=lambda stream: -esterification(stream),
        )
    else:
        return bst.Reaction(
            'LacticAcid + Methanol -> MethylLactate + Water',
            reactant='LacticAcid', rate=esterification,
        )

def create_reactive_LA_separation_system(alg):
    chemicals = tmo.Chemicals(['Water', 'Methanol', 'LacticAcid', 'MethylLactate', 'SuccinicAcid'])
    bst.settings.set_thermo(tmo.Thermo(chemicals, Gamma=UNIFAC2ActivityCoefficients))
    with bst.System('reactive_LA_separation', algorithm=alg) as sys:
        lactic_acid = bst.Stream('lactic_acid', **lactic_acid_feed, T=72.5 + 273.15, P=0.2 * atm)
        fresh_methanol = bst.Stream('fresh_methanol', Methanol=1., P=atm)
        methanol_recycle = bst.Stream('methanol_recycle', P=atm)
        water = bst.Stream('water', Water=hydrolysis_water, T=30 + 273.15, P=atm)
        mixer = bst.Mixer('methanol_mixer', ins=(fresh_methanol, methanol_recycle))

        @mixer.add_specification(run=True, prioritize=True)
        def adjust_fresh_methanol():
            # The methanol fed to the esterification column is constant
            # per kg of lactic acid feed
            methanol = methanol_per_feed * lactic_acid.F_mass
            fresh_methanol.imol['Methanol'] = max(methanol - methanol_recycle.imol['Methanol'], 0.)

        @fresh_methanol.material_balance
        def fresh_methanol_flow_rate():
            # The same specification as an equation for phenomena-based systems
            index = chemicals.index('Methanol')
            recycled = np.zeros(chemicals.size)
            recycled[index] = 1
            total = np.zeros(chemicals.size)
            total[index] = methanol_per_feed * lactic_acid.F_mass
            return ({fresh_methanol: np.ones(chemicals.size), methanol_recycle: recycled}, total)

        # Lactic acid is fed to stage 1 and methanol to stage 19; 
        # stages 1 to 19 are reactive
        esterification = bst.MESHDistillation(
            'esterification', ins=(lactic_acid, mixer-0), outs=('esters', 'heavies'),
            N_stages=21, feed_stages=(1, 19), P=0.2 * atm,
            full_condenser=True, reflux=esterification_reflux,
            stage_specifications={-1: ('Temperature', esterification_reboiler_temperature)},
            stage_reactions={
                i: create_reaction(esterification_catalyst) for i in range(1, 20)
            },
            algorithms=('inside out lle/rxn',),
            LHK=('MethylLactate', 'LacticAcid'),
            use_cache=True,
        )
        esters = esterification-0
        
        # Esters are fed at the same relative height as in the paper and 
        # water to the reboiler; all trays are reactive
        N_stages = hydrolysis_stages
        hydrolysis = bst.MESHDistillation(
            'hydrolysis', ins=(esters, water), outs=('alcohol', 'lactic_acid_product'),
            N_stages=N_stages, feed_stages=(round(32 * N_stages / 89), N_stages - 1), P=atm,
            full_condenser=True, reflux=hydrolysis_reflux,
            stage_specifications={-1: ('Duty', hydrolysis_reboiler_duty * (esters.F_mass + water.F_mass))},
            stage_reactions={
                i: create_reaction(hydrolysis_catalyst, hydrolysis=True) for i in range(1, N_stages - 1)
            },
            algorithms=('inside out lle/rxn',),
            methods=['fixed-point'], # Accelerated iteration takes several times more iterations
            LHK=('Water', 'LacticAcid'),
            use_cache=True,
        )

        @hydrolysis.add_specification(run=True)
        def adjust_reboiler_duty():
            hydrolysis.stages[-1].Q = hydrolysis_reboiler_duty * (esters.F_mass + water.F_mass)

        recovery = bst.MESHDistillation(
            'methanol_recovery', ins=hydrolysis-0, outs=(methanol_recycle, 'wastewater'),
            N_stages=21, feed_stages=(15,), P=atm,
            full_condenser=True, reflux=recovery_reflux,
            bottoms_product_to_feed=recovery_bottoms_to_feed,
            algorithms=('inside out',),
            LHK=('Methanol', 'Water'),
            use_cache=True,
        )
        for column in (esterification, hydrolysis, recovery):
            column.tolerance = column.relative_tolerance = 1e-6
    return sys
