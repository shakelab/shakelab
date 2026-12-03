"""Standalone GMPE examples for the principal ShakeLab source modes.

Run from the repository root with Matplotlib installed:

    python -m shakelab.groundmotion.groundmotion_example

Three ground-motion panels and a separate diagnostic figure demonstrate:

1. Native mode: BragatoSlejko2005 with automatically derived Repi.
2. Native mode: BindiEtAl2011 with an explicitly supplied Rjb.
3. The same AbrahamsonEtAl2014 GMPE with point, finite explicit,
   and magnitude-scaled finite rupture geometry.

Diagnostics use the actual GMPE distance inputs captured by optional
source tracing; they also show finite-rupture map projections in local
ENU coordinates (km). Point and explicit finite share dip, rake,
width and ztor. Scaling changes both rupture size and distances.

All numbers are synthetic illustrations, not earthquake-specific
source calibrations or recommendations about fault geometry.

The provider returns linear-space median intensity measures and
sigma_ln, the standard deviation in natural-log space. Plotting
uses median * exp(+/- sigma_ln) when sigma is available.
"""

from __future__ import annotations

from math import exp, isfinite

import matplotlib.pyplot as plt

from shakelab.groundmotion.providers import (
    GroundMotionProvider,
    ScenarioEvent,
)
from shakelab.groundmotion.field import compute_field
from shakelab.libutils.geodeticN.primitives import WgsMesh, WgsPoint
from shakelab.site.collection import SiteCollection
from shakelab.libutils.geodeticN.transform import (
    MetricFrame,
    MetricPoint,
    metric_to_wgs,
    geo_to_enu,
)


def logspace_km(start: float, stop: float, count: int) -> list[float]:
    """Return positive logarithmically spaced distances in kilometres."""
    if count < 2 or not 0 < start < stop:
        raise ValueError("Require count >= 2 and 0 < start < stop.")
    return [
        start * (stop / start) ** (index / (count - 1))
        for index in range(count)
    ]


def eastward_sites(
    origin: WgsPoint,
    offsets_km: list[float],
) -> list[WgsPoint]:
    """Generate surface sites at positive East offsets from an epicentre."""
    frame = MetricFrame(ref_geo=origin, orientation="enu")
    sites = []
    for offset in offsets_km:
        point = MetricPoint(
            offset * 1000.0, 0.0, 0.0, frame=frame,
        )
        geographic = metric_to_wgs(point, frame=frame)
        sites.append(WgsPoint(
            geographic.longitude, geographic.latitude, 0.0,
        ))
    return sites


def draw_curve(
    ax,
    x_km: list[float],
    median: list[float],
    sigma_ln: list[float],
    label: str,
) -> None:
    """Draw median and (when available) its natural-log sigma band."""
    (line,) = ax.plot(x_km, median, label=label)
    if all(isfinite(sigma) and sigma >= 0 for sigma in sigma_ln):
        lower = [
            value * exp(-sigma)
            for value, sigma in zip(median, sigma_ln)
        ]
        upper = [
            value * exp(sigma)
            for value, sigma in zip(median, sigma_ln)
        ]
        ax.fill_between(
            x_km, lower, upper, alpha=0.15, color=line.get_color(),
        )


def native_repi_example(ax, offsets_km, sites) -> None:
    """Use the automatic epicentral distance in native mode."""
    event = ScenarioEvent.from_lonlat_depth(
        5.5, 13.10, 46.05, 10.0, magnitude_type="ML",
    )
    provider = GroundMotionProvider.gmpe(
        "BragatoSlejko2005",
        config={"source_geometry": "native"},
    )
    layer = compute_field(event, WgsMesh(sites), provider, "PGA")["PGA"]
    draw_curve(
        ax, offsets_km, layer.median, layer.sigma_ln,
        "Bragato–Slejko 2005 (native Repi)",
    )
    ax.set_title("Native: derived Repi")


def native_explicit_example(ax, offsets_km, sites) -> None:
    """Supply synthetic Rjb values explicitly in native mode."""
    event = ScenarioEvent.from_lonlat_depth(
        6.0, 13.10, 46.05, 10.0,
        magnitude_type="Mw",
        source_parameters={"rake": 90.0},
    )
    provider = GroundMotionProvider.gmpe(
        "BindiEtAl2011",
        config={"source_geometry": "native"},
    )
    # An illustrative supplied Rjb vector; it is not inferred from the
    # hypocentre and should not be treated as a real rupture distance.
    rjb_km = offsets_km
    collection = SiteCollection(sites, {"vs30": 600.0})
    layer = compute_field(
        event, collection, provider, "PGA", distances={"rjb": rjb_km},
    )["PGA"]
    draw_curve(
        ax, rjb_km, layer.median, layer.sigma_ln,
        "Bindi et al. 2011 (explicit Rjb)",
    )
    ax.set_title("Native: supplied Rjb")


def source_geometry_comparison(ax, offsets_km, sites) -> dict:
    """Compare three geometries and return actual GMPE distance traces."""
    event = ScenarioEvent.from_lonlat_depth(
        6.2, 13.10, 46.05, 7.0, magnitude_type="Mw",
    )
    site_parameters = {
        "vs30": 500.0,
        "vs30measured": True,
        "z1pt0": 300.0,
    }
    common_source = {
        "strike": 120.0,
        "dip": 35.0,
        "rake": 90.0,
    }

    point = GroundMotionProvider.gmpe(
        "AbrahamsonEtAl2014",
        config={
            "source_geometry": "point",
            "record_source_trace": True,
            "source_parameters": {
                **common_source,
                "width": 12.0,
                "ztor": 2.0,
            },
        },
    )
    explicit = GroundMotionProvider.gmpe(
        "AbrahamsonEtAl2014",
        config={
            "source_geometry": "finite",
            "record_source_trace": True,
            "source_parameters": {
                **common_source,
                "length": 20.0,
                "width": 12.0,
                "ztor": 2.0,
                "along_fraction": 0.5,
            },
        },
    )
    scaled = GroundMotionProvider.gmpe(
        "AbrahamsonEtAl2014",
        config={
            "source_geometry": "finite",
            "record_source_trace": True,
            "source_parameters": {
                **common_source,
                "aspect_ratio": 2.0,
                "lower_seismogenic_depth": 15.0,
            },
            "source_scaling": {
                "model": "ThingbaijamEtAl2017",
                "style": "auto",
            },
        },
    )

    cases = {}
    for key, provider, label in [
        ("point", point, "Point approximation"),
        ("explicit", explicit, "Finite explicit"),
        ("scaled", scaled, "Finite with scaling"),
    ]:
        collection = SiteCollection(sites, site_parameters)
        layer = compute_field(event, collection, provider, "PGA")["PGA"]
        draw_curve(ax, offsets_km, layer.median, layer.sigma_ln, label)
        cases[key] = {
            "label": label,
            "source": provider.resolve_source(event),
            "trace": provider.source_trace()[0],
        }
    ax.set_title("Same event and GMPE, three geometries")
    return {"event": event, "sites": sites, "cases": cases}


def diagnostic_figure(offsets_km, diagnostics) -> None:
    """Show actual GMPE distances and projected rupture footprints."""
    event = diagnostics["event"]
    sites = diagnostics["sites"]
    cases = diagnostics["cases"]
    fig, axes = plt.subplots(2, 3, figsize=(17, 10))

    titles = {
        "rrup": "Rrup: minimum 3-D distance",
        "rjb": "Rjb: horizontal projection distance",
        "rx": "Rx: signed cross-strike offset",
        "ry0": "Ry0: beyond-edge along-strike distance",
    }
    for metric, ax in zip(titles, axes.flat[:4]):
        for case in cases.values():
            values = case["trace"]["distances"][metric]["values_km"]
            ax.plot(offsets_km, values, label=case["label"])
        ax.set_xscale("log")
        ax.set_xlabel("Epicentral East offset (km)")
        ax.set_ylabel("Distance (km)")
        ax.set_title(titles[metric])
        ax.grid(True, which="both", alpha=0.3)
        ax.legend(fontsize="small")
        # Linear y: Rjb/Ry0 may be zero and Rx can be negative.

    map_ax = axes[1, 1]
    frame = MetricFrame(ref_geo=event.epicentre, orientation="enu")
    site_xyz = [geo_to_enu(site, frame) for site in sites]
    map_ax.plot(
        [xyz[0] / 1000.0 for xyz in site_xyz],
        [xyz[1] / 1000.0 for xyz in site_xyz],
        "k.-", linewidth=1.0, markersize=2, label="Surface sites",
    )
    map_ax.plot(0, 0, "k*", markersize=12, label="Epicentre")
    for key in ("explicit", "scaled"):
        plane = cases[key]["source"].rupture
        vertices = [geo_to_enu(v, frame) for v in plane.vertices]
        east = [xyz[0] / 1000.0 for xyz in vertices]
        north = [xyz[1] / 1000.0 for xyz in vertices]
        map_ax.plot(
            east + [east[0]], north + [north[0]],
            linewidth=2, label=cases[key]["label"],
        )
    map_ax.set_title("Rupture projections (local ENU)")
    map_ax.set_xlabel("East (km)")
    map_ax.set_ylabel("North (km)")
    map_ax.set_aspect("equal", adjustable="box")
    # Focus on the near-source geometry; distant sites remain in the
    # attenuation and distance plots.
    map_ax.set_xlim(-25.0, 65.0)
    map_ax.set_ylim(-35.0, 35.0)
    map_ax.grid(True, alpha=0.3)
    map_ax.legend(fontsize="small")

    summary = axes[1, 2]
    summary.set_axis_off()
    lines = [
        "Synthetic Mw 6.2, hypocentral depth 7 km",
        "Strike 120°, dip 35°, rake 90°",
        "",
        "Point: no surface; finite GMPE metrics",
        "approximated from epicentral/hypocentral",
        "distances and oriented offsets.",
    ]
    for key in ("explicit", "scaled"):
        plane = cases[key]["source"].rupture
        lines.extend([
            "",
            cases[key]["label"] + ":",
            f"  length = {plane.length:.2f} km",
            f"  width  = {plane.width:.2f} km",
            f"  area   = {plane.area:.2f} km²",
            f"  ztor   = {plane.ztor:.2f} km",
        ])
    lines.extend([
        "",
        "Point and explicit finite share",
        "dip, rake, width and ztor.",
        "Bands: GMPE sigma only, NOT scaling",
        "or geometry uncertainty.",
    ])
    summary.text(
        0.02, 0.98, "\n".join(lines),
        transform=summary.transAxes, va="top",
        family="monospace", fontsize=9,
    )
    fig.suptitle("Source geometry and distance diagnostics")
    fig.tight_layout()


def main() -> None:
    """Plot generic examples of ShakeLab source handling."""
    origin = WgsPoint(13.10, 46.05, 0.0)
    offsets_km = logspace_km(1.0, 200.0, 50)
    sites = eastward_sites(origin, offsets_km)

    fig, axes = plt.subplots(1, 3, figsize=(17, 5))
    native_repi_example(axes[0], offsets_km, sites)
    native_explicit_example(axes[1], offsets_km, sites)
    diagnostics = source_geometry_comparison(
        axes[2], offsets_km, sites,
    )

    for index, ax in enumerate(axes):
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_ylabel("PGA (g)")
        ax.set_xlabel(
            "Supplied Rjb (km)" if index == 1
            else "Epicentral East offset (km)"
        )
        ax.grid(True, which="both", alpha=0.3)
        ax.legend(fontsize="small")

    fig.tight_layout()
    diagnostic_figure(offsets_km, diagnostics)
    plt.show()


if __name__ == "__main__":
    main()
