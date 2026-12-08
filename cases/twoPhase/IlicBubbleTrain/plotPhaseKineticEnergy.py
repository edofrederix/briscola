#!/usr/bin/env python3
"""
Read Briscola phaseKineticEnergy.dat and (optionally) a Basilisk
stderr log, then plot phase energies / velocities and compare the
gas-phase axial velocity <Ux>_g  vs  Basilisk <ugx>.
"""

from pathlib import Path
import re
import argparse

import numpy as np
import matplotlib.pyplot as plt


# ============================================================
# Basilisk log parser  (stderr lines from the bubble-train case)
# ============================================================

LINE_RE = re.compile(
    r"""
    \bi=(?P<i>\d+)\s+
    t=(?P<t>[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)\s+
    .*?
    <ugx>=(?P<ugx>[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)\s+
    .*?
    \bReb=(?P<Reb>[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)
    """,
    re.VERBOSE,
)


def parse_basilisk_log(path: Path):
    """Return t, ugx, Reb arrays from a Basilisk stderr log."""
    times, ugx, reb = [], [], []
    with path.open() as f:
        for line in f:
            m = LINE_RE.search(line)
            if not m:
                continue
            times.append(float(m.group("t")))
            ugx.append(float(m.group("ugx")))
            reb.append(float(m.group("Reb")))
    if not times:
        raise RuntimeError(f"No matching Basilisk log lines in {path}")
    return (
        np.asarray(times),
        np.asarray(ugx),
        np.asarray(reb),
    )


# ============================================================
# CLI
# ============================================================

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument(
    "--dat",
    type=Path,
    default=Path("postProcessing/phaseKineticEnergy/phaseKineticEnergy.dat"),
    help="Briscola phaseKineticEnergy.dat path",
)
parser.add_argument(
    "--log",
    type=Path,
    default=None,
    help="Basilisk stderr log (optional). If given, <ugx> is overlaid.",
)
parser.add_argument(
    "--out",
    type=Path,
    default=None,
    help="Output directory for plots (default: same as the .dat file)",
)
parser.add_argument(
    "--ref-ub",
    type=float,
    default=None,
    help="Optional reference bubble velocity (horizontal line)",
)
parser.add_argument(
    "--no-ref",
    action="store_true",
    help="Do not draw the Ub reference line",
)
args = parser.parse_args()

path = args.dat
if not path.exists():
    raise FileNotFoundError(f"{path} not found. Run the case first.")

out = args.out if args.out is not None else path.parent
out.mkdir(parents=True, exist_ok=True)


# ============================================================
# Read Briscola data
# ============================================================

names = [
    "t",
    "V_liquid",
    "V_gas",
    "M_liquid",
    "M_gas",
    "KE_liquid",
    "KE_gas",
    "KE_total",
    "Uliq_x",
    "Uliq_y",
    "Uliq_z",
    "Ugas_x",
    "Ugas_y",
    "Ugas_z",
    "KEtrans_liquid",
    "KEtrans_gas",
    "KEinternal_liquid",
    "KEinternal_gas",
]

data = np.loadtxt(path, comments="#")
if data.ndim == 1:
    data = data[None, :]

if data.shape[1] != len(names):
    raise RuntimeError(
        f"Expected {len(names)} columns, found {data.shape[1]}"
    )

d = {name: data[:, i] for i, name in enumerate(names)}


# ============================================================
# Optional Basilisk log
# ============================================================

basilisk = None
if args.log is not None:
    if not args.log.exists():
        raise FileNotFoundError(f"Basilisk log not found: {args.log}")
    t_b, ugx_b, reb_b = parse_basilisk_log(args.log)
    basilisk = {"t": t_b, "ugx": ugx_b, "Reb": reb_b}
    print(f"Basilisk log: {len(t_b)} samples, "
          f"t ∈ [{t_b[0]:.4g}, {t_b[-1]:.4g}], "
          f"last <ugx> = {ugx_b[-1]:.6g}")


# ============================================================
# Derived quantities (Briscola)
# ============================================================

Uperp_gas = np.sqrt(d["Ugas_y"] ** 2 + d["Ugas_z"] ** 2)
Uperp_liquid = np.sqrt(d["Uliq_y"] ** 2 + d["Uliq_z"] ** 2)
Urel_x = d["Ugas_x"] - d["Uliq_x"]
Qx = d["V_gas"] * d["Ugas_x"] + d["V_liquid"] * d["Uliq_x"]


# ============================================================
# 1. Integral kinetic energies
# ============================================================

fig, ax = plt.subplots(figsize=(7.2, 4.6))
ax.plot(d["t"], d["KE_gas"], label="Gas/bubble KE")
ax.plot(d["t"], d["KE_liquid"], label="Liquid KE")
ax.plot(d["t"], d["KE_total"], label="Total KE")
ax.set_xlabel("t")
ax.set_ylabel("Integral kinetic energy")
ax.grid(alpha=0.25)
ax.legend(frameon=False)
fig.tight_layout()
fig.savefig(out / "kinetic_energy_vs_time.png", dpi=220)
fig.savefig(out / "kinetic_energy_vs_time.pdf")
plt.close(fig)


# ============================================================
# 2. Axial phase-mean velocity  (+ Basilisk comparison)
# ============================================================

fig, ax = plt.subplots(figsize=(7.2, 4.6))

ax.plot(d["t"], d["Ugas_x"], label=r"Briscola $\langle U_x\rangle_g$")
ax.plot(d["t"], d["Uliq_x"], label=r"Briscola $\langle U_x\rangle_l$")
ax.plot(
    d["t"],
    Urel_x,
    linestyle="--",
    label=r"Briscola $\langle U_x\rangle_g-\langle U_x\rangle_l$",
)

if basilisk is not None:
    ax.plot(
        basilisk["t"],
        basilisk["ugx"],
        color="C3",
        lw=1.6,
        label=r"Basilisk $\langle u_{g,x}\rangle$",
    )

if args.ref_ub is not None and not args.no_ref:
    ax.axhline(
        args.ref_ub,
        color="0.4",
        ls=":",
        lw=1.2,
        label=rf"Reference $U_b$ = {args.ref_ub:.4g}",
    )

ax.axhline(0.0, linewidth=0.8, color="k", alpha=0.4)
ax.set_xlabel("t")
ax.set_ylabel("Phase-mean axial velocity")
ax.grid(alpha=0.25)
ax.legend(frameon=False)
fig.tight_layout()
fig.savefig(out / "phase_mean_axial_velocity_vs_time.png", dpi=220)
fig.savefig(out / "phase_mean_axial_velocity_vs_time.pdf")
plt.close(fig)


# ============================================================
# 2b. Direct comparison panel (only when Basilisk log is present)
# ============================================================

if basilisk is not None:
    fig, (ax_u, ax_re) = plt.subplots(
        2, 1, sharex=True, figsize=(7.2, 6.0), constrained_layout=True
    )

    ax_u.plot(
        d["t"], d["Ugas_x"],
        label=r"Briscola $\langle U_x\rangle_g$",
    )
    ax_u.plot(
        basilisk["t"], basilisk["ugx"],
        color="C3", lw=1.6,
        label=r"Basilisk $\langle u_{g,x}\rangle$",
    )
    if args.ref_ub is not None and not args.no_ref:
        ax_u.axhline(
            args.ref_ub, color="0.4", ls=":", lw=1.2,
            label=rf"inferred $U_b$ = {args.ref_ub:.4g}",
        )
    ax_u.set_ylabel(r"Gas axial velocity")
    ax_u.grid(alpha=0.25)
    ax_u.legend(frameon=False)

    ax_re.plot(
        basilisk["t"], basilisk["Reb"],
        color="C1", lw=1.4,
        label=r"Basilisk $Re_b$",
    )
    ax_re.set_xlabel("t")
    ax_re.set_ylabel(r"$Re_b$")
    ax_re.grid(alpha=0.25)
    ax_re.legend(frameon=False)

    fig.suptitle("Briscola vs Basilisk: gas velocity and $Re_b$")
    fig.savefig(out / "Briscola_vs_basilisk_ugx_Reb.png", dpi=220)
    fig.savefig(out / "Briscola_vs_basilisk_ugx_Reb.pdf")
    plt.close(fig)

    # Save aligned comparison series (Briscola times only; Basilisk
    # interpolated onto them for a quantitative residual).
    overlap = (d['t'] >= basilisk['t'][0]) & (d['t'] <= basilisk['t'][-1])
    t = d['t'][overlap]
    ugx_on_of = np.interp(t, basilisk['t'], basilisk['ugx'])
    residual = d['Ugas_x'][overlap] - ugx_on_of
    np.savetxt(
        out / "Briscola_vs_basilisk_ugx.txt",
        np.column_stack([t, d["Ugas_x"][overlap], ugx_on_of, residual]),
        header="t  Ugas_x_Briscola  ugx_Basilisk_interp  residual",
        comments="",
        fmt="%.12g",
    )
    print(f"Wrote comparison table → {out / 'Briscola_vs_basilisk_ugx.txt'}")
    if residual.size:
        print(f"  residual (Briscola - Basilisk)  mean = {residual.mean():.4e}  "
          f"rms = {np.sqrt(np.mean(residual**2)):.4e}  "
          f"max |r| = {np.max(np.abs(residual)):.4e}")


# ============================================================
# 3. Gas/bubble lateral velocities
# ============================================================

fig, ax = plt.subplots(figsize=(7.2, 4.6))
ax.plot(d["t"], d["Ugas_y"], label=r"$\langle U_y\rangle_g$")
ax.plot(d["t"], d["Ugas_z"], label=r"$\langle U_z\rangle_g$")
ax.plot(d["t"], Uperp_gas, linestyle="--", label=r"$|\langle\mathbf{U}_\perp\rangle_g|$")
ax.axhline(0.0, linewidth=0.8)
ax.set_xlabel("t")
ax.set_ylabel("Gas phase-mean lateral velocity")
ax.grid(alpha=0.25)
ax.legend(frameon=False)
fig.tight_layout()
fig.savefig(out / "gas_lateral_velocity_vs_time.png", dpi=220)
fig.savefig(out / "gas_lateral_velocity_vs_time.pdf")
plt.close(fig)


# ============================================================
# 4. Liquid lateral velocities
# ============================================================

fig, ax = plt.subplots(figsize=(7.2, 4.6))
ax.plot(d["t"], d["Uliq_y"], label=r"$\langle U_y\rangle_l$")
ax.plot(d["t"], d["Uliq_z"], label=r"$\langle U_z\rangle_l$")
ax.plot(d["t"], Uperp_liquid, linestyle="--", label=r"$|\langle\mathbf{U}_\perp\rangle_l|$")
ax.axhline(0.0, linewidth=0.8)
ax.set_xlabel("t")
ax.set_ylabel("Liquid phase-mean lateral velocity")
ax.grid(alpha=0.25)
ax.legend(frameon=False)
fig.tight_layout()
fig.savefig(out / "liquid_lateral_velocity_vs_time.png", dpi=220)
fig.savefig(out / "liquid_lateral_velocity_vs_time.pdf")
plt.close(fig)


# ============================================================
# 5. Direct comparison of lateral drift
# ============================================================

fig, ax = plt.subplots(figsize=(7.2, 4.6))
ax.plot(d["t"], Uperp_gas, label=r"$|\langle\mathbf{U}_\perp\rangle_g|$")
ax.plot(d["t"], Uperp_liquid, label=r"$|\langle\mathbf{U}_\perp\rangle_l|$")
ax.set_xlabel("t")
ax.set_ylabel("Phase-mean lateral speed")
ax.grid(alpha=0.25)
ax.legend(frameon=False)
fig.tight_layout()
fig.savefig(out / "phase_lateral_speed_vs_time.png", dpi=220)
fig.savefig(out / "phase_lateral_speed_vs_time.pdf")
plt.close(fig)


# ============================================================
# 6. Bubble translational vs internal kinetic energy
# ============================================================

fig, ax = plt.subplots(figsize=(7.2, 4.6))
ax.plot(d["t"], d["KEtrans_gas"], label="Bubble translational KE")
ax.plot(d["t"], d["KEinternal_gas"], label="Bubble internal/deformation KE")
ax.set_xlabel("t")
ax.set_ylabel("Bubble kinetic energy")
ax.grid(alpha=0.25)
ax.legend(frameon=False)
fig.tight_layout()
fig.savefig(out / "bubble_ke_decomposition_vs_time.png", dpi=220)
fig.savefig(out / "bubble_ke_decomposition_vs_time.pdf")
plt.close(fig)


# ============================================================
# 7. Streamwise volume-flux check
# ============================================================

fig, ax = plt.subplots(figsize=(7.2, 4.6))
ax.plot(
    d["t"],
    Qx,
    label=r"$V_g\langle U_x\rangle_g + V_l\langle U_x\rangle_l$",
)
ax.axhline(0.0, linewidth=0.8)
ax.set_xlabel("t")
ax.set_ylabel("Net streamwise volume flux")
ax.grid(alpha=0.25)
ax.legend(frameon=False)
fig.tight_layout()
fig.savefig(out / "streamwise_volume_flux_vs_time.png", dpi=220)
fig.savefig(out / "streamwise_volume_flux_vs_time.pdf")
plt.close(fig)


# ============================================================
# Console summary
# ============================================================

print()
print("Latest phase-mean velocities (OpenFOAM)")
print("---------------------------------------")
print(f"t              = {d['t'][-1]:.8g}")
print(f"<Ux>_gas       = {d['Ugas_x'][-1]: .8e}")
print(f"<Uy>_gas       = {d['Ugas_y'][-1]: .8e}")
print(f"<Uz>_gas       = {d['Ugas_z'][-1]: .8e}")
print(f"|<Uperp>_gas|  = {Uperp_gas[-1]: .8e}")
print()
print(f"<Ux>_liquid    = {d['Uliq_x'][-1]: .8e}")
print(f"<Uy>_liquid    = {d['Uliq_y'][-1]: .8e}")
print(f"<Uz>_liquid    = {d['Uliq_z'][-1]: .8e}")
print(f"|<Uperp>_liq|  = {Uperp_liquid[-1]: .8e}")
print()
print(f"Urel_x         = {Urel_x[-1]: .8e}")
print(f"Qx             = {Qx[-1]: .8e}")

if basilisk is not None:
    print()
    print("Latest Basilisk values")
    print("----------------------")
    print(f"t              = {basilisk['t'][-1]:.8g}")
    print(f"<ugx>          = {basilisk['ugx'][-1]: .8e}")
    print(f"Reb            = {basilisk['Reb'][-1]: .8e}")

print()
print(f"Wrote diagnostic plots to {out}")
