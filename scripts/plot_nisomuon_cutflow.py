#!/usr/bin/env python3
"""Plot the GEN-filter-conditional acceptance and reco efficiency for merged signal."""
import argparse
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", help="Merged ROOT file for one signal mass and era")
    parser.add_argument("output", type=Path, help="Output filename prefix")
    args = parser.parse_args()

    import ROOT

    ROOT.gROOT.SetBatch(True)
    source = ROOT.TFile.Open(args.input, "READ")
    if not source or source.IsZombie():
        parser.error(f"Could not open {args.input}")

    definitions = (
        ("acceptance", "Fiducial", "AcceptanceDen", "Acceptance given GEN filter"),
        ("efficiency", "EfficiencyNum", "Fiducial", "Reconstruction efficiency"),
    )
    axes = (
        ("Pt", "Truth p_{T}(#mu#mu) [GeV]", ""),
        ("DR", "Truth #DeltaR(j,#mu#mu)", ""),
        ("PtDR", "Truth p_{T}(#mu#mu) [GeV]", "Truth #DeltaR(j,#mu#mu)"),
    )
    for name, passed, total, title in definitions:
        for suffix, xlabel, ylabel in axes:
            denom = source.Get(f"Cutflow/{total}_{suffix}")
            numer = source.Get(f"Cutflow/{passed}_{suffix}")
            if not denom:
                print(f"Skipping {name} {suffix}: no denominator histogram")
                continue
            ratio = denom.Clone(f"{name}_{suffix}")
            ratio.SetDirectory(0)
            ratio.Reset()
            if numer:
                # The numerator is a subset filled with the same event weights.
                ratio.Divide(numer, denom, 1., 1., "B")

            canvas = ROOT.TCanvas("cutflow", "", 800, 650)
            if ylabel:
                canvas.SetRightMargin(0.16)
                ratio.SetTitle(f"{title};{xlabel};{ylabel};{title}")
                ratio.Draw("COLZ")
            else:
                ratio.SetTitle(f"{title};{xlabel};{title}")
                ratio.SetMarkerStyle(20)
                ratio.Draw("E1")
            canvas.SaveAs(f"{args.output}_{name}_{suffix}.pdf")
            canvas.Close()
    source.Close()


if __name__ == "__main__":
    main()
