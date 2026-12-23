# -*- coding: utf-8 -*-
"""
Recovery of lactic acid by reactive distillation with methanol or ethanol:
an esterification column, a hydrolysis column, and the recovery and recycle
of the alcohol. Conditions are from the methanol and ethanol systems in:

Su, C.-Y.; Yu, C.-C.; Chien, I.-L.; Ward, J. D. Plant-Wide Economic Comparison
of Lactic Acid Recovery Processes by Reactive Distillation with Different
Alcohols. Ind. Eng. Chem. Res. 2013, 52, 11070-11083.

Methanol is recovered in one column. Ethanol is recovered by extractive
distillation with ethylene glycol, which is recovered in another column and 
recycled. 

Vapors follow the Hayden-O'Connell equation of state and liquids UNIFAC 2.0
activity coefficients (the paper uses Hayden-O'Connell with the association
parameters built into Aspen Plus, which it does not list, and UNIQUAC). 

The systems are simplified: mixing energies are ideal, lactic acid dimerizes
on the reactive trays but does not form larger oligomers (there are none in
the stream tables of the paper), and the hydrolysis column of the methanol system has 60 stages
(89 in the paper) with the same total catalyst. The preconcentrator and the
pump between the esterification and hydrolysis columns are not included. 
Stage 0 is the condenser and the last stage is the reboiler. The pressure of
each column is linear from the top to the bottoms pressure in the paper. 
Specifications other than temperatures and duties are by weight.
Reflux ratios are estimated from the condenser duties and distillate flow
rates in the paper. The bottoms of each esterification column is specified by
its fraction of acids by weight (lactic acid, its dimer, and the heavy 
impurity), so that unreacted lactic acid leaves with the heavy impurity: 
that of the paper in the methanol system (the reboiler is at 270 degC; 236 
degC in the paper) and 90 wt % in the ethanol system (99 wt % in the paper). 
The recycled glycol is cooled to 60 degC, which closes the energy balance of 
the extractive distillation column in the paper (the cooler is not in the 
paper).

Heats of formation of liquid lactic acid and methyl lactate at 298.15 K are
from combustion calorimetry of the L-enantiomers:

Emel'yanenko, V. N.; Verevkin, S. P.; Schick, C.; Stepurko, E. N.; Roganov,
G. N.; Georgieva, M. K. The Thermodynamic Properties of S-Lactic Acid.
Russ. J. Phys. Chem. A 2010, 84, 1491-1497.

Verevkin, S. P.; Emel'yanenko, V. N.; Pimerzin, A. A.; Yermalayeu, A. V.
How Much Different Are Thermochemical Properties of Enantiomers and Their
Racemates? Thermochemical Properties of Enantiopure and Racemate of Methyl-
and Butyl Lactates. J. Chem. Phys. 2018, 149, 054506.

"""
import biosteam as bst
import thermosteam as tmo
import numpy as np
import pandas as pd
from math import exp, pi
from thermosteam.constants import R
from thermosteam.equilibrium import (
    UNIFAC2ActivityCoefficients, 
    HaydenOConnellFugacityCoefficients, 
    HaydenOConnellPoyintingCorrectionFactors,
)

__all__ = (
    'create_reactive_LA_MeOH_separation_system',
    'create_reactive_LA_EtOH_separation_system',
    'compare_reactive_LA_separation_with_paper',
)

atm = 101325. # Pa
lactic_acid_feed = dict(LacticAcid=4.174, Water=5.460, SuccinicAcid=0.531) # kmol / hr
lactic_acid_feed_mass = 537.05 # kg / hr
#: Fraction of lactic acid, its dimer, and the heavy impurity by weight in the 
#: bottoms of each esterification column; the rest is water, alcohol, and ester.
#: Methanol system: stream 5 in Table 8 of the paper. Ethanol system: 0.987 in 
#: the paper (stream 5 in Table 10), at which the column does not converge yet.
esterification_bottoms_purity = {'Methanol': 0.9922, 'Ethanol': 0.90}
heavy_acids = ('LacticAcid', 'DilacticAcid', 'SuccinicAcid')

#: Kinetics of the esterification of lactic acid with each alcohol from 
#: Table 1 of the paper, given as (Af, Ef, Ar, Er, by_activity):
#:
#:     r = m * (kf * a_LacticAcid * a_Alcohol - kr * a_Ester * a_Water)
#:     kf = Af * exp(-Ef / (R * T))
#:     kr = Ar * exp(-Er / (R * T))
#:
#: r          : reaction rate [kmol / s]
#: m          : catalyst mass [kg]
#: Af, Ar     : pre-exponential factors of the forward and reverse 
#:              reactions [kmol / (kg-catalyst s)]
#: Ef, Er     : activation energies of the forward and reverse reactions
#:              [J / mol]
#: a          : activities if by_activity is True; mol fractions otherwise
esterification_kinetics = {
    'Methanol': (2.98e4, 51300, 2.74e2, 47200, True),
    'Ethanol': (6.52e3, 48000, 2.72e3, 48000, False),
}

#: Kinetics of the dimerization of lactic acid from Table 2 of the paper, 
#: given as (Af, Ef, Ar, Er):
#:
#:     r = m * (kf * x_LacticAcid**2 - kr * x_DilacticAcid * x_Water)
#:     kf = Af * exp(-Ef / (R * T))
#:     kr = Ar * exp(-Er / (R * T))
#:
#: r          : reaction rate [kmol / s]; 2 lactic acids react per reaction
#: m          : catalyst mass [kg]
#: Af, Ar     : pre-exponential factors of the forward and reverse 
#:              reactions [kmol / (kg-catalyst s)]
#: Ef, Er     : activation energies of the forward and reverse reactions
#:              [J / mol]
#: x          : mol fractions
dimerization_kinetics = (1.10e1, 52000, 5.54e1, 52000)

def catalyst_mass(diameter):
    # Catalyst on a reactive tray [kg]: half of the liquid holdup at a weir 
    # height of 4 in. with a catalyst density of 770 kg / m3
    return 0.5 * (pi / 4 * diameter**2 * 0.1016) * 770

def create_reaction(alcohol, ester, catalyst_mass, hydrolysis=False):
    # Rates are returned in kmol / hr of the reactant
    chemicals = bst.settings.chemicals
    Gamma = bst.settings.get_thermo().Gamma(chemicals)
    Water, Alcohol, LacticAcid, Ester, DilacticAcid = chemicals.indices(
        ['Water', alcohol, 'LacticAcid', ester, 'DilacticAcid']
    )
    Af, Ef, Ar, Er, by_activity = esterification_kinetics[alcohol]
    Af_dimer, Ef_dimer, Ar_dimer, Er_dimer = dimerization_kinetics
    capacity = 3600 * catalyst_mass # kg-catalyst s / hr
    T_max = 120 + 273.15

    def esterification(stream):
        # Lactic acid + alcohol <-> ester + water
        F_mol = stream.F_mol
        if not F_mol: return 0. # Without liquid, there is no reaction
        T = stream.T
        if T > T_max: T = T_max
        x = stream.mol.to_array() / F_mol
        a = Gamma(x, T) * x if by_activity else x
        kf = Af * exp(-Ef / (R * T))
        kr = Ar * exp(-Er / (R * T))
        return capacity * (kf * a[LacticAcid] * a[Alcohol] - kr * a[Ester] * a[Water])

    def dimerization(stream):
        # 2 lactic acid <-> dilactic acid + water
        F_mol = stream.F_mol
        if not F_mol: return 0.
        T = stream.T
        if T > T_max: T = T_max
        x = stream.mol.to_array() / F_mol
        kf = Af_dimer * exp(-Ef_dimer / (R * T))
        kr = Ar_dimer * exp(-Er_dimer / (R * T))
        return 2 * capacity * (kf * x[LacticAcid]**2 - kr * x[DilacticAcid] * x[Water])

    if hydrolysis:
        main_reaction = bst.Reaction(
            f'{ester} + Water -> LacticAcid + {alcohol}',
            reactant=ester, rate=lambda stream: -esterification(stream),
        )
    else:
        main_reaction = bst.Reaction(
            f'LacticAcid + {alcohol} -> {ester} + Water',
            reactant='LacticAcid', rate=esterification,
        )
    return bst.ParallelReaction([
        main_reaction,
        bst.Reaction('2 LacticAcid -> DilacticAcid + Water', reactant='LacticAcid', rate=dimerization),
    ])

def create_acids():
    # Boiling point of succinic acid by the vapor pressure model; the one in 
    # the databank (507 K) is where it decomposes
    SuccinicAcid = tmo.Chemical('SuccinicAcid', Tb=591.25)
    # Heat of formation of liquid lactic acid at 298.15 K [J / mol]: crystal 
    # (-700.1 kJ / mol) plus fusion (14.7 kJ / mol), Emel'yanenko et al. (2010).
    # Its dipole moment [D] is missing in the databank (the vapor model is 
    # not sensitive to it): a B3LYP/6-31G(d) calculation (WebMO job 417761, 
    # University of Wisconsin-Madison).
    LacticAcid = tmo.Chemical('LacticAcid', Hf=-685.4e3, dipole=2.34)
    # Pure component properties of the dimer are those of an isomer in the
    # databank. The heat of dimerization is neglected.
    DilacticAcid = tmo.Chemical('DilacticAcid', search_ID='Dilactic acid')
    DilacticAcid.UNIFAC.set_group_counts_by_name({'CH3': 2, 'CH': 2, 'OH': 1, 'COOH': 1, 'COO': 1})
    DilacticAcid.Hf = 2 * LacticAcid.Hf - tmo.Chemical('Water').Hf
    # Mean radius of gyration of the dimer [m] for the vapor model, computed 
    # as those in thermosteam.hayden_oconnell (lowest energy conformer by the
    # MMFF94 force field in RDKit)
    tmo.hayden_oconnell.radii_of_gyration[DilacticAcid.CAS] = 4.67e-10
    return LacticAcid, DilacticAcid, SuccinicAcid

def set_thermo(chemicals):
    # Lactic acid and succinic acid dimerize in the vapor; the saturated vapor
    # of each chemical has the same fugacity as its liquid. Liquid mixing
    # energies are ideal (no activity coefficients are given to the mixture).
    chemicals = tmo.Chemicals(chemicals)
    chemicals.compile()
    bst.settings.set_thermo(
        tmo.Thermo(
            chemicals, 
            # mixture=tmo.HaydenOConnellMixture.from_chemicals(chemicals),
            Gamma=UNIFAC2ActivityCoefficients,
            # Phi=HaydenOConnellFugacityCoefficients,
            # PCF=HaydenOConnellPoyintingCorrectionFactors,
        )
    )

def create_reactive_LA_MeOH_separation_system(alg):
    # bst.MESHDistillation.inside_vle_decomposition = 'bubble point'
    LacticAcid, DilacticAcid, SuccinicAcid = create_acids()
    # Heat of formation of liquid methyl lactate at 298.15 K [J / mol], 
    # Verevkin et al. (2018). Its dipole moment [D] is missing in the 
    # databank: the databank value of ethyl lactate.
    MethylLactate = tmo.Chemical('MethylLactate', Hf=-647.3e3, dipole=2.40)
    set_thermo(['Water', 'Methanol', LacticAcid, MethylLactate, SuccinicAcid, DilacticAcid])
    chemicals = bst.settings.chemicals
    methanol_per_feed = 16.695 * chemicals.Methanol.MW / lactic_acid_feed_mass # kg methanol / kg lactic acid feed
    hydrolysis_reboiler_duty = 520.453 * 3600 / 1257.9 # kJ / kg of ester and water feeds
    N_hydrolysis = 60
    esterification_catalyst = catalyst_mass(0.601)
    hydrolysis_catalyst = catalyst_mass(0.413) * 87 / (N_hydrolysis - 2)
    with bst.System('reactive_LA_MeOH_separation', algorithm=alg) as sys:
        lactic_acid = bst.Stream('lactic_acid', **lactic_acid_feed, T=72.5 + 273.15, P=0.2 * atm)
        fresh_methanol = bst.Stream('fresh_methanol', Methanol=1., P=atm)
        methanol_recycle = bst.Stream('methanol_recycle', P=atm)
        water = bst.Stream('water', Water=14., T=30 + 273.15, P=atm)
        mixer = bst.Mixer('methanol_mixer', ins=(fresh_methanol, methanol_recycle))
        @mixer.add_specification(prioritize=True)
        def adjust_fresh_methanol():
            # The methanol fed to the esterification column is constant
            # per kg of lactic acid feed
            methanol = methanol_per_feed * lactic_acid.F_mass
            fresh_methanol.imass['Methanol'] = max(methanol - methanol_recycle.imass['Methanol'], 0.)
            mixer.run()
            mixer.outs[0].imass['Methanol'] = methanol

        @fresh_methanol.material_balance
        def fresh_methanol_flow_rate():
            # The same specification as an equation for phenomena-based systems
            index = chemicals.index('Methanol')
            recycled = np.zeros(chemicals.size)
            recycled[index] = 1
            total = np.zeros(chemicals.size)
            total[index] = methanol_per_feed * lactic_acid.F_mass / chemicals.Methanol.MW # kmol / hr
            return ({fresh_methanol: np.ones(chemicals.size), methanol_recycle: recycled}, total)

        # Lactic acid is fed to stage 1 and methanol to stage 19; 
        # stages 1 to 19 are reactive
        esterification = bst.MESHDistillation(
            'esterification', ins=(lactic_acid, mixer-0), outs=('esters', 'heavies'),
            N_stages=21, feed_stages=(1, 19), P=(0.2 * atm, 0.347 * atm),
            full_condenser=True, reflux=0.14,
            specifications_by_weight=True,
            stage_specifications={-1: ('Bottoms purity', (heavy_acids, esterification_bottoms_purity['Methanol']))},
            stage_reactions={
                i: create_reaction('Methanol', 'MethylLactate', esterification_catalyst) for i in range(1, 20)
            },
            algorithms=('inside out lle/rxn',),
            LHK=('MethylLactate', 'LacticAcid'),
            use_cache=True,
        )
        esters = esterification-0
        
        # Esters are fed at the same relative height as in the paper and 
        # water to the reboiler; all trays are reactive
        hydrolysis = bst.MESHDistillation(
            'hydrolysis', ins=(esters, water), outs=('alcohol', 'lactic_acid_product'),
            N_stages=N_hydrolysis, feed_stages=(round(32 * N_hydrolysis / 89), N_hydrolysis - 1), 
            P=(atm, 1.762 * atm), full_condenser=True, reflux=0.35,
            specifications_by_weight=True,
            stage_specifications={-1: ('Duty', hydrolysis_reboiler_duty * (esters.F_mass + water.F_mass))},
            stage_reactions={
                i: create_reaction('Methanol', 'MethylLactate', hydrolysis_catalyst, hydrolysis=True) 
                for i in range(1, N_hydrolysis - 1)
            },
            algorithms=('inside out lle/rxn',),
            # methods=['fixed-point'], # Accelerated iteration takes several times more iterations
            LHK=('Water', 'LacticAcid'),
            use_cache=True,
        )

        @hydrolysis.add_specification(run=True, phenomena=True)
        def adjust_reboiler_duty():
            hydrolysis.stages[-1].Q = hydrolysis_reboiler_duty * (esters.F_mass + water.F_mass)

        recovery = bst.MESHDistillation(
            'methanol_recovery', ins=hydrolysis-0, outs=(methanol_recycle, 'wastewater'),
            N_stages=21, feed_stages=(15,), P=(atm, 1.139 * atm),
            full_condenser=True, reflux=1.0,
            specifications_by_weight=True,
            bottoms_product_to_feed=311.02 / 842.56, # kg / kg; streams 10 and 11 in Table 8 of the paper
            algorithms=('inside out',),
            LHK=('Methanol', 'Water'),
            use_cache=True,
        )
        recovery.outer_loop_parameters = 'state'
        for column in (esterification, hydrolysis, recovery):
            column.tolerance = column.relative_tolerance = 1e-6
        # From the first guess, one step from 1% to the full reaction rate
        # halves the time of the default (10 steps)
        esterification.homotopy_continuation_steps = hydrolysis.homotopy_continuation_steps = 5
    return sys

def create_reactive_LA_EtOH_separation_system(alg):
    LacticAcid, DilacticAcid, SuccinicAcid = create_acids()
    set_thermo(['Water', 'Ethanol', LacticAcid, 'EthylLactate', SuccinicAcid, DilacticAcid, 'EthyleneGlycol'])
    chemicals = bst.settings.chemicals
    ethanol_per_feed = 16.688 * chemicals.Ethanol.MW / lactic_acid_feed_mass # kg ethanol / kg lactic acid feed
    glycol_per_feed = 20.001 * chemicals.EthyleneGlycol.MW / lactic_acid_feed_mass # kg ethylene glycol / kg lactic acid feed
    hydrolysis_reboiler_duty = 384.787 * 3600 / 1343.0 # kJ / kg of ester and water feeds
    esterification_catalyst = catalyst_mass(0.666)
    hydrolysis_catalyst = catalyst_mass(0.384)
    with bst.System('reactive_LA_EtOH_separation', algorithm=alg) as sys:
        lactic_acid = bst.Stream('lactic_acid', **lactic_acid_feed, T=72.5 + 273.15, P=0.2 * atm)
        fresh_ethanol = bst.Stream('fresh_ethanol', Ethanol=1., P=atm)
        ethanol_recycle = bst.Stream('ethanol_recycle', P=atm)
        fresh_glycol = bst.Stream('fresh_glycol', EthyleneGlycol=1., T=30 + 273.15, P=atm)
        glycol_recycle = bst.Stream('glycol_recycle', P=atm)
        water = bst.Stream('water', Water=6., T=30 + 273.15, P=atm)
        ethanol_mixer = bst.Mixer('ethanol_mixer', ins=(fresh_ethanol, ethanol_recycle))

        @ethanol_mixer.add_specification
        def do_nothing(): pass # The mixer runs in the specification of the esterification column

        # Lactic acid is fed to stage 1 and ethanol to stage 27; 
        # stages 1 to 27 are reactive
        esterification = bst.MESHDistillation(
            'esterification', ins=(lactic_acid, ethanol_mixer-0), outs=('esters', 'heavies'),
            N_stages=29, feed_stages=(1, 27), P=(0.2 * atm, 0.391 * atm),
            full_condenser=True, reflux=0.20,
            specifications_by_weight=True,
            stage_specifications={-1: ('Bottoms purity', (heavy_acids, esterification_bottoms_purity['Ethanol']))},
            stage_reactions={
                i: create_reaction('Ethanol', 'EthylLactate', esterification_catalyst) for i in range(1, 28)
            },
            algorithms=('inside out lle/rxn',),
            # methods=['fixed-point'], # Accelerated iteration takes several times more iterations
            LHK=('EthylLactate', 'LacticAcid'),
            use_cache=True,
        )
        esters = esterification-0

        @esterification.add_specification(run=True)
        def adjust_fresh_ethanol():
            # The ethanol fed to the esterification column is constant per kg
            # of lactic acid feed
            ethanol = ethanol_per_feed * lactic_acid.F_mass
            fresh_ethanol.imass['Ethanol'] = max(ethanol - ethanol_recycle.imass['Ethanol'], 0.)
            ethanol_mixer._run()
            ethanol_mixer.outs[0].imass['Ethanol'] = ethanol

        @fresh_ethanol.material_balance
        def fresh_ethanol_flow_rate():
            # The same specification as an equation for phenomena-based systems
            index = chemicals.index('Ethanol')
            recycled = np.zeros(chemicals.size)
            recycled[index] = 1
            total = np.zeros(chemicals.size)
            total[index] = ethanol_per_feed * lactic_acid.F_mass / chemicals.Ethanol.MW # kmol / hr
            return ({fresh_ethanol: np.ones(chemicals.size), ethanol_recycle: recycled}, total)

        # Esters are fed to stage 7 and water to the reboiler; all trays are reactive
        hydrolysis = bst.MESHDistillation(
            'hydrolysis', ins=(esters, water), outs=('alcohol', 'lactic_acid_product'),
            N_stages=29, feed_stages=(7, 28), P=(atm, 1.198 * atm),
            full_condenser=True, reflux=0.08,
            specifications_by_weight=True,
            stage_specifications={-1: ('Duty', hydrolysis_reboiler_duty * (esters.F_mass + water.F_mass))},
            stage_reactions={
                i: create_reaction('Ethanol', 'EthylLactate', hydrolysis_catalyst, hydrolysis=True) 
                for i in range(1, 28)
            },
            algorithms=('inside out lle/rxn',),
            # methods=['fixed-point'],
            LHK=('Water', 'LacticAcid'),
            use_cache=True,
        )

        @hydrolysis.add_specification(run=True, phenomena=True)
        def adjust_reboiler_duty():
            hydrolysis.stages[-1].Q = hydrolysis_reboiler_duty * (esters.F_mass + water.F_mass)

        glycol_mixer = bst.Mixer('glycol_mixer', ins=(fresh_glycol, glycol_recycle))

        @glycol_mixer.add_specification
        def do_nothing(): pass # The mixer runs in the specification of the extractive distillation column

        # Glycol is fed to stage 10 and the alcohol to stage 26
        extractive_distillation = bst.MESHDistillation(
            'extractive_distillation', ins=(glycol_mixer-0, hydrolysis-0), outs=(ethanol_recycle, 'wet_glycol'),
            N_stages=36, feed_stages=(10, 26), P=(atm, 1.758 * atm),
            full_condenser=True, reflux=0.15,
            specifications_by_weight=True,
            bottoms_product_to_feed=1401.11 / 2171.32, # kg / kg; streams 11 and 12 in Table 10 of the paper
            algorithms=('inside out',),
            LHK=('Ethanol', 'Water'),
            use_cache=True,
        )

        @extractive_distillation.add_specification(run=True)
        def adjust_fresh_glycol():
            # The glycol fed to the extractive distillation column is constant
            # per kg of lactic acid feed
            glycol = glycol_per_feed * lactic_acid.F_mass
            fresh_glycol.imass['EthyleneGlycol'] = max(glycol - glycol_recycle.imass['EthyleneGlycol'], 0.)
            glycol_mixer._run()
            glycol_mixer.outs[0].imass['EthyleneGlycol'] = glycol

        @fresh_glycol.material_balance
        def fresh_glycol_flow_rate():
            index = chemicals.index('EthyleneGlycol')
            recycled = np.zeros(chemicals.size)
            recycled[index] = 1
            total = np.zeros(chemicals.size)
            total[index] = glycol_per_feed * lactic_acid.F_mass / chemicals.EthyleneGlycol.MW # kmol / hr
            return ({fresh_glycol: np.ones(chemicals.size), glycol_recycle: recycled}, total)

        glycol_recovery = bst.MESHDistillation(
            'glycol_recovery', ins=extractive_distillation-1, outs=('wastewater', 'hot_glycol'),
            N_stages=6, feed_stages=(2,), P=(atm, 1.08 * atm),
            full_condenser=True, reflux=0.55,
            specifications_by_weight=True,
            bottoms_product_to_feed=1239.89 / 1401.26, # kg / kg; streams 13 and 14 in Table 10 of the paper
            algorithms=('inside out',),
            LHK=('Water', 'EthyleneGlycol'),
            use_cache=True,
        )
        glycol_cooler = bst.HXutility('glycol_cooler', ins=glycol_recovery-1, outs=glycol_recycle, T=60 + 273.15)
        for column in (esterification, hydrolysis, extractive_distillation, glycol_recovery):
            column.tolerance = column.relative_tolerance = 1e-6
    return sys

def compare_reactive_LA_separation_with_paper(alcohol='MeOH'):
    """
    Return a table with the recovery and purity of lactic acid, the purity of 
    the recycled alcohol, and the flow rate of fresh alcohol of the simulated
    system and of the paper for the given alcohol ('MeOH' or 'EtOH').
    
    """
    # Values of the paper are from its stream tables (Tables 8 and 10). 
    # Lactic acid in the product includes its dimer (2 mol lactic acid per mol).
    if alcohol == 'MeOH':
        sys = create_reactive_LA_MeOH_separation_system('sequential modular')
        name = 'methanol'
        paper = [100 * (3.837 + 2 * 0.113) / 4.174, 88.0, 99.0, 0.200]
    elif alcohol == 'EtOH':
        sys = create_reactive_LA_EtOH_separation_system('sequential modular')
        name = 'ethanol'
        paper = [100 * (3.980 + 2 * 0.020) / 4.174, 88.0, 99.0, 0.035]
    else:
        raise ValueError("alcohol must be either 'MeOH' or 'EtOH'")
    sys.simulate(design_and_cost=False)
    stream = sys.flowsheet.stream
    feed = stream.lactic_acid
    product = stream.lactic_acid_product
    fresh_alcohol = stream['fresh_' + name]
    recycle = stream[name + '_recycle']
    simulated = [
        100 * (product.imol['LacticAcid'] + 2 * product.imol['DilacticAcid']) / feed.imol['LacticAcid'],
        100 * product.imass['LacticAcid', 'DilacticAcid'].sum() / product.F_mass,
        100 * recycle.imol[name.capitalize()] / recycle.F_mol,
        fresh_alcohol.F_mol,
    ]
    return pd.DataFrame(
        {'BioSTEAM': simulated, 'Su et al. (2013)': paper},
        index=[
            'Lactic acid recovery [%]', 
            'Lactic acid purity [wt %]', 
            f'Recycled {name} purity [mol %]', 
            f'Fresh {name} [kmol/hr]',
        ],
    )
