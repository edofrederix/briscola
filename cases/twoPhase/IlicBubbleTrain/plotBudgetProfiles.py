#!/usr/bin/env python3
"""Plot streamwise-averaged liquid Frederix diagnostics at the Ilic stations."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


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
        + 2 * fraction * np.einsum("ni,nj,nij->n", velocity, velocity, mean_gradient)
        - np.sum(velocity * vector("djfuiuj"), axis=1)
        - np.sum(second_moment * mean_gradient, axis=(1, 2))
        - 0.5 * np.sum(velocity * vector("djfuiui"), axis=1)
        - 0.5 * mean("fuiui") * div_velocity
    )
    return pressure, viscous, turbulent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--profiles", type=Path,
                        default=Path("postProcessing/IlicBudgetProfiles"))
    args = parser.parse_args()
    files = sorted(args.profiles.glob("liquid_primitives_rank_*.csv"))
    if not files:
        parser.error(f"No rank CSV files in {args.profiles}")

    tables = []
    for path in files:
        with path.open() as stream:
            stream.readline()
            if not any(line.strip() for line in stream):
                continue
        tables.append(np.atleast_1d(np.genfromtxt(path, delimiter=",", names=True)))
    if not tables:
        parser.error("The profile CSVs contain no station samples")
    rows = np.concatenate(tables)
    if not all(np.isfinite(rows[name]).all() for name in rows.dtype.names):
        parser.error("The profile CSVs contain non-finite values")

    coordinates = np.column_stack([rows[name] for name in ("station", "x", "y", "z")])
    if np.unique(coordinates, axis=0).shape[0] != len(rows):
        parser.error("Duplicate profile coordinates. Check for stale rank CSVs.")

    for station in np.unique(rows["station"]):
        data = rows[rows["station"] == station]
        y = np.unique(data["y"])
        if len(y) != 64 or any(np.count_nonzero(data["y"] == v) != 64 for v in y):
            parser.error(f"Station {station:g} does not cover the expected 64 x 64 plane")

        def mean(name):
            return np.array([data[name][data["y"] == v].mean() for v in y])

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
        covariance = tensor("uidjf") - velocity[:, :, None] * grad_fraction[:, None, :]
        stress = tensor("frederixFSigma")
        i1 = np.sum(velocity * vector("frederixSigmaGamma"), axis=1)
        i1 -= mean("frederixUSigmaGamma")
        i2 = np.sum(stress * covariance, axis=(1, 2)) / denominator
        p1 = np.sum(velocity * vector("frederixPressureSigmaGamma"), axis=1)
        p1 -= mean("frederixUPressureSigmaGamma")
        p2 = mean("frederixFPressureStress") * np.trace(
            covariance, axis1=1, axis2=2
        ) / denominator

        fig, axes = plt.subplots(2, 2, sharex=True, figsize=(9, 6),
                                 constrained_layout=True)
        axes[0, 0].plot(y, fraction, label="Liquid fraction")
        axes[0, 1].plot(y, velocity[:, 0], label="Mean liquid rise velocity")
        axes[1, 0].plot(y, tke, label="Conditional liquid TKE")
        axes[1, 1].plot(y, i1, label="Frederix I1")
        axes[1, 1].plot(y, i2, label="Frederix I2")
        axes[1, 1].plot(y, p1 + p2, label="Pressure contribution")
        axes[1, 1].plot(y, i1 + i2 - p1 - p2, label="Viscous contribution")
        for ax in axes.flat:
            ax.grid(alpha=0.25)
            ax.legend(frameon=False)
        for ax in axes[1]:
            ax.set_xlabel("Wall-normal position y")
        fig.suptitle(f"Ilic liquid profiles at station z ≈ {station:g}")
        fig.savefig(args.profiles / f"frederix_station_{station:g}.pdf")
        plt.close(fig)

        pressure, viscous, turbulent = diffusion_terms(
            mean, vector, tensor, denominator, velocity, grad_fraction
        )
        fig, axes = plt.subplots(3, 1, sharex=True, figsize=(7, 8),
                                 constrained_layout=True)
        for ax, label, values in zip(
            axes, ("Pressure diffusion", "Viscous diffusion", "Turbulent transport"),
            (pressure, viscous, turbulent)
        ):
            ax.plot(y, values)
            ax.axhline(0, color="0.5", linewidth=0.8)
            ax.grid(alpha=0.25)
            ax.set_ylabel(label)
        axes[-1].set_xlabel("Wall-normal position y")
        fig.suptitle(f"Phase-weighted liquid diffusion at station z ≈ {station:g}")
        fig.savefig(args.profiles / f"diffusion_station_{station:g}.pdf")
        plt.close(fig)


if __name__ == "__main__":
    main()
