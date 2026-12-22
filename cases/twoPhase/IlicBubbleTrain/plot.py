#!/usr/bin/env python3
"""Plot the Ilic bubble-train phase histories and averaged budget profiles."""

import argparse
from bisect import bisect_left
import os
from pathlib import Path
import re
import sys

import matplotlib.pyplot as plt
import numpy as np

CASE = Path(__file__).resolve().parent
STYLE_DIR = (CASE / "../../../scripts").resolve()
if not (STYLE_DIR / "figStyle.py").is_file() and os.environ.get("BRISCOLA"):
    STYLE_DIR = Path(os.environ["BRISCOLA"]) / "scripts"

if (STYLE_DIR / "figStyle.py").is_file():
    sys.path.insert(0, str(STYLE_DIR))
    import figStyle as fs
else:
    fs = None


def save_plot(fig, path, png):
    fig.savefig(path)
    if png:
        fig.savefig(path.with_suffix(".png"), dpi=220)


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


def read_history(path):
    """Read legacy and centroid-extended histories, including restarts."""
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
        "xg",
        "yg",
        "zg",
    ]
    times, rows = [], []
    with path.open() as stream:
        for number, line in enumerate(stream, 1):
            values = line.partition("#")[0].split()
            if not values:
                continue
            if len(values) not in (18, 21):
                raise RuntimeError(
                    f"{path}:{number}: expected 18 or 21 columns"
                )
            row = [float(value) for value in values]
            if not np.isfinite(row[:18]).all():
                raise RuntimeError(f"{path}:{number}: non-finite phase history")
            if times and row[0] <= times[-1]:
                # A restart supersedes previously written samples from that
                # time.
                start = bisect_left(times, row[0])
                del times[start:]
                del rows[start:]
            times.append(row[0])
            rows.append(row + [np.nan] * (len(names) - len(row)))
    if not rows:
        raise RuntimeError(f"{path} contains no phase history samples")
    data = np.asarray(rows)
    return {name: data[:, i] for i, name in enumerate(names)}


def plot_trajectory(d, out, png):
    """Unwrap unit-period x coordinates within each available history
    segment."""
    valid = np.flatnonzero(np.isfinite(d["xg"]))
    if not valid.size:
        return

    displacement = np.full_like(d["t"], np.nan)
    crossings = np.full_like(d["t"], np.nan)
    segments = np.split(valid, np.flatnonzero(np.diff(valid) != 1) + 1)
    for indices in segments:
        x = d["xg"][indices]
        steps = np.diff(x)
        wraps = -np.rint(steps)
        crossings[indices] = np.r_[0, np.cumsum(wraps)]
        displacement[indices] = x - x[0] + crossings[indices]

    fig, axes = plt.subplots(2, 2, sharex=True, figsize=(9, 6),
                             constrained_layout=True)
    for ax, values, label in zip(
        axes.flat, (displacement, d["xg"], d["yg"], d["zg"]),
        ("Unwrapped rise distance", "Periodic centroid x",
         "Wall-normal centroid y", "Periodic centroid z")
    ):
        ax.plot(d["t"], values)
        ax.set_ylabel(label)
        ax.grid(alpha=0.25)
    for ax in axes[1]:
        ax.set_xlabel("t")
    save_plot(fig, out / "bubble_trajectory_vs_time.pdf", png)
    plt.close(fig)

    np.savetxt(
        out / "bubble_trajectory.csv",
        np.column_stack([d[key] for key in ("t", "xg", "yg", "zg")]
                        + [displacement, crossings]),
        delimiter=",", fmt="%.12g", comments="",
        header="t,xg,yg,zg,rise_distance,net_periodic_crossings",
    )
    last = valid[-1]
    print(f"Latest centroid segment: rise distance = {displacement[last]:.6g}, "
          f"net periodic crossings = {crossings[last]:.0f}")


def plot_history(args):
    path = args.dat
    if not path.exists():
        raise FileNotFoundError(f"{path} not found. Run the case first.")

    out = args.out if args.out is not None else path.parent
    out.mkdir(parents=True, exist_ok=True)
    d = read_history(path)

    # Optional Basilisk log

    basilisk = None
    if args.log is not None:
        if not args.log.exists():
            raise FileNotFoundError(f"Basilisk log not found: {args.log}")
        t_b, ugx_b, reb_b = parse_basilisk_log(args.log)
        basilisk = {"t": t_b, "ugx": ugx_b, "Reb": reb_b}
        print(f"Basilisk log: {len(t_b)} samples, "
              f"t ∈ [{t_b[0]:.4g}, {t_b[-1]:.4g}], "
              f"last <ugx> = {ugx_b[-1]:.6g}")


    # Derived quantities (Briscola)

    Uperp_gas = np.sqrt(d["Ugas_y"] ** 2 + d["Ugas_z"] ** 2)
    Uperp_liquid = np.sqrt(d["Uliq_y"] ** 2 + d["Uliq_z"] ** 2)
    Urel_x = d["Ugas_x"] - d["Uliq_x"]
    Qx = d["V_gas"] * d["Ugas_x"] + d["V_liquid"] * d["Uliq_x"]


    # 1. Integral kinetic energies

    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    ax.plot(d["t"], d["KE_gas"], label="Gas/bubble KE")
    ax.plot(d["t"], d["KE_liquid"], label="Liquid KE")
    ax.plot(d["t"], d["KE_total"], label="Total KE")
    ax.set_xlabel("t")
    ax.set_ylabel("Integral kinetic energy")
    ax.grid(alpha=0.25)
    ax.legend(frameon=False)
    fig.tight_layout()
    save_plot(fig, out / "kinetic_energy_vs_time.pdf", args.png)
    plt.close(fig)


    # 2. Axial phase-mean velocity  (+ Basilisk comparison)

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
    save_plot(fig, out / "phase_mean_axial_velocity_vs_time.pdf", args.png)
    plt.close(fig)


    # 2b. Direct comparison panel (only when Basilisk log is present)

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
        save_plot(fig, out / "Briscola_vs_basilisk_ugx_Reb.pdf", args.png)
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
        print("Wrote comparison table → "
              f"{out / 'Briscola_vs_basilisk_ugx.txt'}")
        if residual.size:
            print("  residual (Briscola - Basilisk)  "
                  f"mean = {residual.mean():.4e}  "
                  f"rms = {np.sqrt(np.mean(residual**2)):.4e}  "
                  f"max |r| = {np.max(np.abs(residual)):.4e}")


    # 3. Gas/bubble lateral velocities

    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    ax.plot(d["t"], d["Ugas_y"], label=r"$\langle U_y\rangle_g$")
    ax.plot(d["t"], d["Ugas_z"], label=r"$\langle U_z\rangle_g$")
    ax.plot(d["t"], Uperp_gas, linestyle="--",
            label=r"$|\langle\mathbf{U}_\perp\rangle_g|$")
    ax.axhline(0.0, linewidth=0.8)
    ax.set_xlabel("t")
    ax.set_ylabel("Gas phase-mean lateral velocity")
    ax.grid(alpha=0.25)
    ax.legend(frameon=False)
    fig.tight_layout()
    save_plot(fig, out / "gas_lateral_velocity_vs_time.pdf", args.png)
    plt.close(fig)


    # 4. Liquid lateral velocities

    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    ax.plot(d["t"], d["Uliq_y"], label=r"$\langle U_y\rangle_l$")
    ax.plot(d["t"], d["Uliq_z"], label=r"$\langle U_z\rangle_l$")
    ax.plot(d["t"], Uperp_liquid, linestyle="--",
            label=r"$|\langle\mathbf{U}_\perp\rangle_l|$")
    ax.axhline(0.0, linewidth=0.8)
    ax.set_xlabel("t")
    ax.set_ylabel("Liquid phase-mean lateral velocity")
    ax.grid(alpha=0.25)
    ax.legend(frameon=False)
    fig.tight_layout()
    save_plot(fig, out / "liquid_lateral_velocity_vs_time.pdf", args.png)
    plt.close(fig)


    # 5. Direct comparison of lateral drift

    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    ax.plot(d["t"], Uperp_gas, label=r"$|\langle\mathbf{U}_\perp\rangle_g|$")
    ax.plot(d["t"], Uperp_liquid, label=r"$|\langle\mathbf{U}_\perp\rangle_l|$")
    ax.set_xlabel("t")
    ax.set_ylabel("Phase-mean lateral speed")
    ax.grid(alpha=0.25)
    ax.legend(frameon=False)
    fig.tight_layout()
    save_plot(fig, out / "phase_lateral_speed_vs_time.pdf", args.png)
    plt.close(fig)


    # 6. Bubble translational vs internal kinetic energy

    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    ax.plot(d["t"], d["KEtrans_gas"], label="Bubble translational KE")
    ax.plot(d["t"], d["KEinternal_gas"], label="Bubble internal/deformation KE")
    ax.set_xlabel("t")
    ax.set_ylabel("Bubble kinetic energy")
    ax.grid(alpha=0.25)
    ax.legend(frameon=False)
    fig.tight_layout()
    save_plot(fig, out / "bubble_ke_decomposition_vs_time.pdf", args.png)
    plt.close(fig)


    # 7. Streamwise volume-flux check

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
    save_plot(fig, out / "streamwise_volume_flux_vs_time.pdf", args.png)
    plt.close(fig)


    plot_trajectory(d, out, args.png)

    # Console summary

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


def diffusion_terms(mean, vector, tensor, fraction, velocity, grad_fraction):
    """Return phase-weighted diffusion terms with the Basilisk budget signs."""
    momentum_gradient = tensor("djfui")
    mean_gradient = (
        momentum_gradient - velocity[:, :, None] * grad_fraction[:, None, :]
    ) / fraction[:, None, None]
    div_velocity = np.trace(mean_gradient, axis1=1, axis2=2)
    speed_squared = np.sum(velocity**2, axis=1)
    second_moment = tensor("fuiuj")
    viscous_stress = tensor("fnuSij")
    viscous_divergence = np.column_stack(
        [mean(f"djfnuS{axis}j") for axis in "xyz"]
    )

    pressure = (
        -mean("djfQuj")
        + mean("fQ") * div_velocity
        + np.sum(velocity * vector("djfQ"), axis=1)
    )
    viscous = 2 * (
        mean("uidjfnuSij") + mean("fnuSijdjui")
        - np.sum(velocity * viscous_divergence, axis=1)
        - np.sum(viscous_stress * mean_gradient, axis=(1, 2))
    )
    turbulent = -(
        0.5 * mean("djfuiuiuj")
        + speed_squared * np.trace(momentum_gradient, axis1=1, axis2=2)
        + 2 * fraction * np.einsum(
            "ni,nj,nij->n", velocity, velocity, mean_gradient
        )
        - np.sum(velocity * vector("djfuiuj"), axis=1)
        - np.sum(second_moment * mean_gradient, axis=(1, 2))
        - 0.5 * np.sum(velocity * vector("djfuiui"), axis=1)
        - 0.5 * mean("fuiui") * div_velocity
    )
    return pressure, viscous, turbulent


def station_primitives(data, target, parser):
    """Average complete x-y planes in x, then interpolate primitive moments."""
    x, y = np.unique(data["x"]), np.unique(data["y"])
    for centres in (x, y):
        expected = (np.arange(len(centres)) + 0.5) / len(centres)
        if not np.allclose(centres, expected, rtol=0, atol=1e-6):
            parser.error(f"Station {target:g} has incomplete or nonuniform "
                         "coordinates")
    z = np.unique(data["z"])
    # Legacy CSVs used six significant digits for coordinates.
    exact = np.flatnonzero(np.isclose(z, target, rtol=0, atol=1e-6))
    if exact.size == 1:
        selected = z[exact]
        weights = [1.0]
    else:
        lower, upper = z[z < target], z[z > target]
        if not lower.size or not upper.size:
            parser.error(f"Station {target:g} has no bracketing planes")
        selected = [lower[-1], upper[0]]
        weight = (target - selected[0]) / (selected[1] - selected[0])
        weights = [1 - weight, weight]

    planes = []
    for position in selected:
        plane = data[data["z"] == position]
        if len(plane) != len(x) * len(y):
            parser.error(f"Station {target:g}, z={position:g}: "
                         "incomplete x-y plane")
        order = np.lexsort((plane["x"], plane["y"]))
        plane = plane[order]
        if not (np.array_equal(plane["x"], np.tile(x, len(y)))
                and np.array_equal(plane["y"], np.repeat(y, len(x)))):
            parser.error(f"Station {target:g}, z={position:g}: "
                         "inconsistent coordinates")
        planes.append({name: plane[name].reshape(len(y), len(x)).mean(axis=1)
                       for name in plane.dtype.names
                       if name not in ("station", "x", "y", "z")})

    means = {name: sum(w * plane[name] for w, plane in zip(weights, planes))
             for name in planes[0]}
    return y, means


def plot_phase_statistics(y, station, target, mean, args):
    """Plot phase-weighted velocity and fluctuation moments for both phases."""
    fields = {"Liquid": (1 - mean("alpha_avg"), "fui", "fuiuj"),
              "Gas": (mean("alpha_avg"), "gas_fui", "gas_fuiuj")}
    fig, axes = plt.subplots(2, 4, sharex=True, figsize=(12, 6),
                             constrained_layout=True)
    for row, (phase, (fraction, first, second)) in enumerate(fields.items()):
        denominator = np.where(fraction >= 0.01, fraction, np.nan)
        velocity = np.column_stack([mean(f"{first}_{i}") for i in "xyz"])
        velocity /= denominator[:, None]
        moment = np.column_stack([mean(f"{second}_{i}{i}") for i in "xyz"])
        variance = np.maximum(moment / denominator[:, None] - velocity**2, 0)
        rms = np.sqrt(variance)
        axes[row, 0].plot(y, fraction)
        axes[row, 1].plot(y, velocity[:, 0])
        axes[row, 2].plot(y, 0.5 * variance.sum(axis=1))
        for i, component in enumerate("xyz"):
            axes[row, 3].plot(y, rms[:, i], label=component)
        axes[row, 3].legend(frameon=False)
        for ax, quantity in zip(axes[row], ("Fraction", "Mean rise velocity",
                                            "TKE", "Velocity RMS")):
            ax.set_title(f"{phase} {quantity}")
            ax.grid(alpha=0.25)
    for ax in axes[-1]:
        ax.set_xlabel("Wall-normal position y")
    fig.suptitle(f"Phase-conditioned statistics at z = {target:g} "
                 "(fraction ≥ 0.01)")
    save_plot(fig, args.profiles / f"phase_statistics_station_{station:g}.pdf",
              args.png)
    plt.close(fig)


def plot_profiles(args, parser):
    files = sorted(args.profiles.glob("liquid_primitives_rank_*.csv"))
    if not files:
        parser.error(f"No rank CSV files in {args.profiles}")

    tables = []
    for path in files:
        with path.open() as stream:
            stream.readline()
            if not any(line.strip() for line in stream):
                continue
        tables.append(np.atleast_1d(
            np.genfromtxt(path, delimiter=",", names=True)
        ))
    if not tables:
        parser.error("The profile CSVs contain no station samples")
    if any(table.dtype.names != tables[0].dtype.names for table in tables):
        parser.error("Inconsistent profile CSV columns. "
                     "Check for stale rank CSVs.")
    rows = np.concatenate(tables)
    if not all(np.isfinite(rows[name]).all() for name in rows.dtype.names):
        parser.error("The profile CSVs contain non-finite values")

    coordinates = np.column_stack(
        [rows[name] for name in ("station", "x", "y", "z")]
    )
    if np.unique(coordinates, axis=0).shape[0] != len(rows):
        parser.error("Duplicate profile coordinates. "
                     "Check for stale rank CSVs.")

    stations = {0.492: 31.5 / 64, 0.617: 39.5 / 64}
    for station in np.unique(rows["station"]):
        if station not in stations:
            parser.error(f"Unknown benchmark station {station:g}")
        target = stations[station]
        data = rows[rows["station"] == station]
        y, means = station_primitives(data, target, parser)

        def mean(name):
            return means[name]

        def vector(name):
            return np.column_stack([mean(f"{name}_{axis}") for axis in "xyz"])

        def tensor(name):
            return np.stack([
                np.column_stack([mean(f"{name}_{i}{j}") for j in "xyz"])
                for i in "xyz"
            ], axis=1)

        fraction = 1 - mean("alpha_avg")
        denominator = np.where(fraction > 1e-12, fraction, np.nan)
        velocity = vector("fui") / denominator[:, None]
        tke = 0.5 * (mean("fuiui") / denominator - np.sum(velocity**2, axis=1))
        grad_fraction = vector("djf")
        covariance = (tensor("uidjf")
                      - velocity[:, :, None] * grad_fraction[:, None, :])
        stress = tensor("fSigma")
        i1 = np.sum(velocity * vector("SigmaGamma"), axis=1)
        i1 -= mean("uSigmaGamma")
        i2 = np.sum(stress * covariance, axis=(1, 2)) / denominator
        p1 = np.sum(velocity * vector("pressureSigmaGamma"), axis=1)
        p1 -= mean("uPressureSigmaGamma")
        p2 = mean("fPressureStress") * np.trace(
            covariance, axis1=1, axis2=2
        ) / denominator

        fig, axes = plt.subplots(2, 2, sharex=True, figsize=(9, 6),
                                 constrained_layout=True)
        axes[0, 0].plot(y, fraction, label="Liquid fraction")
        axes[0, 1].plot(y, velocity[:, 0], label="Mean liquid rise velocity")
        axes[1, 0].plot(y, tke, label="Conditional liquid TKE")
        axes[1, 1].plot(y, i1, label="I1")
        axes[1, 1].plot(y, i2, label="I2")
        axes[1, 1].plot(y, p1 + p2, label="Pressure contribution")
        axes[1, 1].plot(y, i1 + i2 - p1 - p2, label="Viscous contribution")
        for ax in axes.flat:
            ax.grid(alpha=0.25)
            ax.legend(frameon=False)
        for ax in axes[1]:
            ax.set_xlabel("Wall-normal position y")
        fig.suptitle(f"Ilic liquid profiles at station z = {target:g}")
        save_plot(fig, args.profiles / f"budget_station_{station:g}.pdf",
                  args.png)
        plt.close(fig)

        pressure, viscous, turbulent = diffusion_terms(
            mean, vector, tensor, denominator, velocity, grad_fraction
        )
        fig, axes = plt.subplots(3, 1, sharex=True, figsize=(7, 8),
                                 constrained_layout=True)
        for ax, label, values in zip(
            axes,
            ("Pressure diffusion", "Viscous diffusion", "Turbulent transport"),
            (pressure, viscous, turbulent)
        ):
            ax.plot(y, values)
            ax.axhline(0, color="0.5", linewidth=0.8)
            ax.grid(alpha=0.25)
            ax.set_ylabel(label)
        axes[-1].set_xlabel("Wall-normal position y")
        fig.suptitle("Phase-weighted liquid diffusion at station "
                     f"z = {target:g}")
        save_plot(fig, args.profiles / f"diffusion_station_{station:g}.pdf",
                  args.png)
        plt.close(fig)

        gas_columns = ([f"gas_fui_{i}" for i in "xyz"]
                       + [f"gas_fuiuj_{i}{i}" for i in "xyz"])
        if all(name in means for name in gas_columns):
            plot_phase_statistics(y, station, target, mean, args)
        elif any(name in means for name in gas_columns):
            parser.error("Incomplete gas velocity moments in profile CSVs")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--history-only", action="store_true",
                      help="plot phase histories and bubble trajectory only")
    mode.add_argument("--profiles-only", action="store_true",
                      help="plot averaged phase statistics and liquid budget "
                           "profiles only")
    parser.add_argument("--dat", type=Path,
                        default=Path("postProcessing/phaseKineticEnergy/"
                                     "phaseKineticEnergy.dat"),
                        help="Briscola phase kinetic-energy history")
    parser.add_argument("--profiles", type=Path,
                        default=Path("postProcessing/IlicBudgetProfiles"),
                        help="directory containing per-rank budget "
                             "primitive CSVs")
    parser.add_argument("--log", type=Path,
                        help="optional Basilisk stderr log for a velocity "
                             "comparison")
    parser.add_argument("--out", type=Path,
                        help="history plot directory "
                             "(default: directory of --dat)")
    parser.add_argument("--ref-ub", type=float,
                        help="optional reference bubble velocity")
    parser.add_argument("--no-ref", action="store_true",
                        help="suppress the reference velocity line")
    parser.add_argument("--png", action="store_true",
                        help="also save PNG copies of the plots")
    args = parser.parse_args()

    if fs is not None:
        fs.prep(plt)
    if not args.profiles_only:
        plot_history(args)
    if not args.history_only:
        plot_profiles(args, parser)


if __name__ == "__main__":
    main()
