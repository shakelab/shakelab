"""Compute and plot a synthetic finite-fault ground-motion scenario.

Run from the repository root with ShakeLab and matplotlib installed:
    python examples/groundmotion/scenario_field.py --output-dir /tmp/field

The source and site distribution are illustrative, not a reconstruction
of a historical earthquake or a regional site model.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np

from shakelab.groundmotion.field import compute_field
from shakelab.groundmotion.fieldio import load_field, save_field
from shakelab.groundmotion.providers import GroundMotionProvider, ScenarioEvent
from shakelab.libutils.geodeticN import mesh_cartesian
from shakelab.site import SiteCollection


IMTS = ("PGA", "PGV", "SA(0.2)", "SA(1.0)")


def build_case(spacing=0.02):
    """Synthetic thrust event, finite scaled rupture and variable Vs30."""
    event = ScenarioEvent.from_lonlat_depth(
        6.2, 13.10, 46.05, 7.0, magnitude_type="Mw",
        source_parameters={"strike": 120., "dip": 35., "rake": 90.},
    )
    mesh = mesh_cartesian(12., 14., 45.5, 47., spacing, spacing)
    lon, lat, _ = mesh.to_arrays()
    # Smooth, explicitly synthetic site model (m/s).
    vs30 = 760. - 460. * np.exp(
        -((lon - 13.1) / 0.5)**2 - ((lat - 45.9) / 0.3)**2,
    )
    sites = SiteCollection(mesh, {"vs30": vs30})
    provider = GroundMotionProvider.gmpe(
        "BooreEtAl2014", config={
            "source_geometry": "finite",
            "source_parameters": {
                "aspect_ratio": 2.0, "lower_seismogenic_depth": 15.0,
            },
            "source_scaling": {
                "model": "ThingbaijamEtAl2017", "style": "auto",
            },
        },
    )
    return event, sites, provider


def plot_field(field, path, *, show=False):
    """Plot separate linear medians with independent, labelled scales."""
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm

    lon, lat, _ = field.mesh.to_arrays()
    event = field.event
    vertices = np.asarray(field.provenance["rupture_vertices"])
    vertices = np.vstack((vertices, vertices[0]))
    fig, axes = plt.subplots(2, 3, figsize=(15, 9), layout="constrained")
    for ax, imt in zip(axes.flat, field.imts):
        layer = field[imt]
        image = ax.pcolormesh(
            lon, lat, np.ma.masked_invalid(layer.median),
            shading="auto", cmap="viridis", norm=LogNorm(),
        )
        fig.colorbar(image, ax=ax, label=layer.unit)
        ax.set_title(f"{imt}: median")
    image = axes.flat[4].pcolormesh(
        lon, lat, field.sites["vs30"], shading="auto", cmap="viridis",
    )
    fig.colorbar(image, ax=axes.flat[4], label="m/s")
    axes.flat[4].set_title("Synthetic Vs30")
    image = axes.flat[5].pcolormesh(
        lon, lat, np.ma.masked_invalid(field["PGA"].sigma_ln),
        shading="auto", cmap="magma",
    )
    fig.colorbar(image, ax=axes.flat[5], label="ln(IM)")
    axes.flat[5].set_title("PGA: total sigma")
    for ax in axes.flat:
        ax.plot(vertices[:, 0], vertices[:, 1], "w-", linewidth=1.2)
        ax.plot(event.longitude, event.latitude, "r*", markersize=8)
        ax.set_xlabel("Longitude (deg)")
        ax.set_ylabel("Latitude (deg)")
        ax.set_aspect(1.0 / np.cos(np.deg2rad(event.latitude)))
    fig.suptitle("Synthetic Mw 6.2 finite-fault scenario — BSSA14")
    fig.savefig(path, dpi=160)
    if show:
        plt.show()
    plt.close(fig)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spacing", type=float, default=0.02)
    parser.add_argument("--output-dir", type=Path, default=Path("field_output"))
    parser.add_argument("--show", action="store_true")
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args(argv)
    if not 0 < args.spacing <= 0.5:
        parser.error("--spacing must be in (0, 0.5] degrees.")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    event, sites, provider = build_case(args.spacing)
    field = compute_field(event, sites, provider, IMTS)
    archive = args.output_dir / "scenario_field.npz"
    figure = args.output_dir / "scenario_field.png"
    if figure.exists() and not args.overwrite:
        raise FileExistsError(figure)
    save_field(field, archive, overwrite=args.overwrite)
    restored = load_field(archive)
    for imt in field.imts:
        np.testing.assert_array_equal(
            restored[imt].median, field[imt].median,
        )
    plot_field(restored, figure, show=args.show)
    print(f"Mesh: {field.mesh.shape}, {field.mesh.size} nodes")
    print(f"Archive: {archive}")
    print(f"Figure: {figure}")
    return restored


if __name__ == "__main__":
    main()
