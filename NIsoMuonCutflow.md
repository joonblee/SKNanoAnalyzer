# NIsoMuon cutflow and DY jet-veto-map study

Run from the repository root after the usual environment setup and rebuild.

```bash
bash run.sh --era Run3 --flags Cutflow,JetVetoMapStudy --dry-run
bash run.sh --era Run3 --flags Cutflow,JetVetoMapStudy
```

`--cutflow` (or `cutflow`) submits the signal list alone. The new modes use
pre-skim inputs and their own output directories. The Run 3 signal list
includes all 13 masses and the corresponding hard-process pT slices.

`Cutflow/Reco` contains the cumulative, nominal generator-normalised weights
starting with all input events. `Cutflow/RecoFiducial` applies that cutflow
within the particle-level fiducial region. Bin centres are 0 (input), 1
(trigger and event quality, including the Run 3 map veto), 2 (two separated
tight AK4 jets), 3 (DeepJet Medium tag), 4 (OS muon kinematics and Medium ID),
5 (both muons in the other jet, with the nominal pair mass floor), and 6
(nominal candidate in the 11–80 GeV fit range). `Cutflow/RecoNominalYield`
has the fully corrected yield at step 6 for the nominal template check.

`Cutflow/Truth` starts after the CMS GEN filter. Its bin centres are 0
(input), 1 (bare status-1 OS pair with a common PDG-32 ancestor), 2 (two
separated AK4 GenJets), 3 (one of the jets has hadron flavour 5), 4 (muon
kinematics), and 5 (both muons are within 0.3 of the other jet). If several
truth pairs are available, the pair with the highest dimuon pT is used.
The separate-jet requirement is evaluated for the same jet pair as the
dimuon association.

Merge the per-slice files for each mass and era before computing the ratios.
The truth mass templates at `Cutflow/FiducialMass` and
`Cutflow/OutOfFiducialMass` sum to the selected nominal template in the
11–80 GeV fit range. The 1D and 2D inputs are stored as `_Pt`, `_DR`
and `_PtDR` histograms under `Cutflow/`:

- `Fiducial / AcceptanceDen` is acceptance conditional on the CMS GEN filter.
- `EfficiencyNum / Fiducial` is the nominal uncorrected reconstruction
  efficiency. `EfficiencyNumSF` contains the corrected numerator expressed
  per unit integrated luminosity.
- The truth DeltaR axis is measured to the closest kinematically eligible
  AK4 GenJet before the topology cuts. Events without a reference jet are
  kept in the DeltaR underflow and included in the pT projection.

```bash
python3 scripts/plot_nisomuon_cutflow.py merged_signal.root cutflow_M40_2022EE
```

`--jet-veto-map-study` submits the two nominal DY samples alone. Both
branches use the same events and nominal selection. The map-on branch
applies the Run 3 event veto. The map-off branch bypasses that veto.
The mass spectra are `JetVetoMap/BJet_on`, `JetVetoMap/BJet_off`,
`JetVetoMap/LightJet_on` and `JetVetoMap/LightJet_off`. Add the nominal DY
slices within each era before computing absolute yields and on/off ratios.
For Run-level yield per luminosity, divide the sum of the era yields by the
sum of their luminosities.
