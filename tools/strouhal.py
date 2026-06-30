#!/usr/bin/env python3
"""
Post-process the cylinder run:
  * read the forceCoeffs output (Cd, Cl vs time)
  * discard the start-up transient
  * FFT the lift coefficient to find the vortex-shedding frequency
  * compute Strouhal number  St = f * D / U   (here D = U = 1, so St = f)
  * report mean Cd and Cl amplitude
  * compare against literature benchmarks

Usage:  python3 tools/strouhal.py
Needs:  numpy, matplotlib   (pip install numpy matplotlib)
"""
import glob, os, sys
import numpy as np

D, U = 1.0, 1.0   # diameter and free-stream speed (so St == shedding frequency)

# literature benchmarks for a 2D laminar cylinder (approximate, for comparison)
BENCH = {40:  dict(St=None, Cd=1.55),
         100: dict(St=0.165, Cd=1.35),
         200: dict(St=0.195, Cd=1.34)}

def find_coeff_file():
    pats = ["postProcessing/forceCoeffs1/*/coefficient.dat",
            "postProcessing/forceCoeffs1/*/forceCoeffs.dat",
            "postProcessing/forceCoeffs1/*/coefficient_*.dat"]
    for p in pats:
        hits = sorted(glob.glob(p))
        if hits:
            return hits[0]
    sys.exit("No forceCoeffs output found - run the solver first (./Allrun).")

def load(path):
    t, cd, cl = [], [], []
    header = []
    for line in open(path):
        line = line.strip()
        if line.startswith("#"):
            header = line.lstrip("#").split()
            continue
        if not line:
            continue
        cols = line.split()
        # column layout varies by version; locate Cd/Cl by header if possible
        try:
            row = [float(x) for x in cols]
        except ValueError:
            continue
        t.append(row[0])
        if header and "Cd" in header and "Cl" in header:
            cd.append(row[header.index("Cd")])
            cl.append(row[header.index("Cl")])
        else:                       # fallback: time Cd Cl ... (common ordering)
            cd.append(row[1]); cl.append(row[3] if len(row) > 3 else row[2])
    return np.array(t), np.array(cd), np.array(cl)

def main():
    f = find_coeff_file()
    print(f"reading {f}")
    t, cd, cl = load(f)
    if len(t) < 50:
        sys.exit("Too few samples - let the simulation run longer.")

    # discard first 40% as start-up transient
    i0 = int(0.4 * len(t))
    tt, cdd, cll = t[i0:], cd[i0:], cl[i0:]

    # resample to a uniform grid (adaptive dt -> uneven spacing) then FFT
    tu = np.linspace(tt[0], tt[-1], len(tt))
    clu = np.interp(tu, tt, cll - cll.mean())
    dt = tu[1] - tu[0]
    spec = np.abs(np.fft.rfft(clu * np.hanning(len(clu))))
    freq = np.fft.rfftfreq(len(clu), d=dt)
    fpeak = freq[1 + np.argmax(spec[1:])]      # skip DC
    St = fpeak * D / U

    cd_mean = cdd.mean()
    cl_amp = 0.5 * (cll.max() - cll.min())

    print("\n--- results ---------------------------------------")
    print(f"  shedding frequency f = {fpeak:.4f} Hz")
    print(f"  Strouhal number  St  = {St:.4f}")
    print(f"  mean drag  Cd        = {cd_mean:.4f}")
    print(f"  lift amplitude  Cl   = {cl_amp:.4f}")
    print("--- vs literature (approx, 2D laminar) ------------")
    for Re, b in BENCH.items():
        s = f"{b['St']}" if b['St'] else "steady (no shedding)"
        print(f"  Re={Re:<4d}  St~{s:<22} Cd~{b['Cd']}")
    print("---------------------------------------------------")
    print("Set your Re in constant/transportProperties and compare the matching row.")

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, 2, figsize=(11, 4))
        ax[0].plot(tt, cll, lw=0.8); ax[0].set(xlabel="time", ylabel="Cl",
                  title="Lift coefficient (vortex shedding)")
        ax[1].plot(freq, spec, lw=0.9); ax[1].axvline(fpeak, color="r", ls="--")
        ax[1].set(xlim=(0, 0.6), xlabel="frequency", ylabel="|FFT(Cl)|",
                  title=f"Spectrum  ->  St = {St:.3f}")
        fig.tight_layout(); fig.savefig("strouhal.png", dpi=130)
        print("saved plot -> strouhal.png")
    except Exception as e:
        print(f"(plot skipped: {e})")

if __name__ == "__main__":
    main()
