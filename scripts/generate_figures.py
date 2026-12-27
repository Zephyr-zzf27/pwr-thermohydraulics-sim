"""
Publication-Grade Archival Vector SVG Figure Generator for `pwr-thermohydraulics-sim`.

Generates 5 crisp white-paper vector SVG figures directly from verified `thermo`
numerical simulations (zero matplotlib dependency):
  1. assets/figures/01-axial-temperature-profiles.svg
  2. assets/figures/02-radial-fuel-pin-profile.svg
  3. assets/figures/03-chf-and-dnbr-margin.svg
  4. assets/figures/04-lofa-scram-transient.svg
  5. assets/figures/05-operating-envelope-map.svg

Author: Zefeng Zhang (Zephyr-zzf27), Harbin Engineering University
"""

from __future__ import annotations

import html
import sys
from pathlib import Path
from typing import Callable, Iterable, List, Tuple

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from thermo import (  # noqa: E402
    DNBR_DESIGN_LIMIT,
    PCT_ECC_LIMIT_C,
    PWRCoreSpec,
    TransientConfig,
    compute_operating_envelope,
    compute_radial_pin_profile,
    evaluate_dnbr,
    simulate_lofa_transient,
    solve_subchannel,
)

OUT_DIR = ROOT / "assets" / "figures"

# Archival Monograph White-Paper Scientific Palette
PAPER = "#FFFFFF"
CARD_BG = "#FAF9F6"
SUBTLE_BG = "#F1EFE9"
OUTER_BORDER = "#E2DFD7"
RULE = "#CBC6BA"
AXIS_INK = "#16181D"
GRID = "#E5E2DA"
TEXT = "#16181D"
TEXT_SEC = "#4B5563"
MUTED = "#6B7280"

PRUSSIAN = "#123B5D"      # Bulk coolant T_b, DNBR, W-3 NU CHF, primary flow
TERRACOTTA = "#9A3412"    # UO2 centerline T_cl, local heat flux q''(z), surface flux
OCHRE = "#B45309"         # Pellet surface T_fs, nuclear power, caution contour
PINE = "#1F6E5C"          # Nominal margin, MDNBR marker, safe recovery
VIOLET = "#5B4B8A"        # Cladding inner T_ci, W-3 EU reference, melt contour
CRIMSON = "#B91C1C"       # 1.30 DNBR limit, 1204 C PCT limit, ATWS breach, T_co
STEEL = "#475569"         # Zircaloy-4 metallic cladding, neutral reference

FONT_SERIF = "'Newsreader', Georgia, 'Times New Roman', serif"
FONT_SANS = "'Inter', 'Segoe UI', -apple-system, BlinkMacSystemFont, sans-serif"
FONT_MONO = "'JetBrains Mono', 'Cascadia Code', Consolas, monospace"


def _svg_header(width: int, height: int, title: str, subtitle: str) -> List[str]:
    esc_title = html.escape(title, quote=True)
    esc_sub = html.escape(subtitle, quote=True)
    return [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" width="{width}" height="{height}" role="img" aria-label="{esc_title}">',
        f'<rect width="{width}" height="{height}" rx="6" fill="{PAPER}" stroke="{OUTER_BORDER}" stroke-width="1.2"/>',
        f'<line x1="28" y1="64" x2="{width - 28}" y2="64" stroke="{OUTER_BORDER}" stroke-width="1"/>',
        f'<text x="30" y="33" fill="{TEXT}" font-family="{FONT_SERIF}" font-size="18.5" font-weight="600" letter-spacing="0.1">{esc_title}</text>',
        f'<text x="30" y="53" fill="{TEXT_SEC}" font-family="{FONT_SANS}" font-size="11.5">{esc_sub}</text>',
        f'<text x="{width - 28}" y="{height - 13}" text-anchor="end" fill="{MUTED}" font-family="{FONT_MONO}" font-size="9.5">pwr-thermohydraulics-sim · HPR1000 Reference (15.5 MPa, 3050 MWth) · Zefeng Zhang / HEU</text>',
    ]


def _polyline(xs: Iterable[float], ys: Iterable[float], color: str, width: float = 2.2, dash: str = "") -> str:
    pts = " ".join(f"{x:.2f},{y:.2f}" for x, y in zip(xs, ys))
    dash_attr = f' stroke-dasharray="{dash}"' if dash else ""
    return f'<polyline fill="none" stroke="{color}" stroke-width="{width}" stroke-linejoin="round" stroke-linecap="round"{dash_attr} points="{pts}"/>'


def _map_lin(val: float, v0: float, v1: float, p0: float, p1: float) -> float:
    return p0 + (val - v0) / (v1 - v0) * (p1 - p0)


def _draw_axes(
    lines: List[str],
    x0: float,
    y0: float,
    w: float,
    h: float,
    xlim: Tuple[float, float],
    ylim: Tuple[float, float],
    xticks: List[float],
    yticks: List[float],
    xlabel: str,
    ylabel: str,
    xfmt: str = "{:.1f}",
    yfmt: str = "{:.0f}",
) -> Tuple[Callable[[float], float], Callable[[float], float]]:
    lines.append(f'<rect x="{x0}" y="{y0}" width="{w}" height="{h}" fill="{PAPER}" stroke="{AXIS_INK}" stroke-width="1.1"/>')

    def sx(v: float) -> float:
        return _map_lin(v, xlim[0], xlim[1], x0, x0 + w)

    def sy(v: float) -> float:
        return _map_lin(v, ylim[0], ylim[1], y0 + h, y0)

    for xt in xticks:
        px = sx(xt)
        if x0 < px < x0 + w:
            lines.append(f'<line x1="{px:.2f}" y1="{y0}" x2="{px:.2f}" y2="{y0 + h}" stroke="{GRID}" stroke-width="0.9"/>')
        lines.append(f'<line x1="{px:.2f}" y1="{y0 + h}" x2="{px:.2f}" y2="{y0 + h + 4.5}" stroke="{AXIS_INK}" stroke-width="1"/>')
        lines.append(
            f'<text x="{px:.2f}" y="{y0 + h + 18}" text-anchor="middle" fill="{TEXT_SEC}" font-family="{FONT_MONO}" font-size="10.2">{xfmt.format(xt)}</text>'
        )
    for yt in yticks:
        py = sy(yt)
        if y0 < py < y0 + h:
            lines.append(f'<line x1="{x0}" y1="{py:.2f}" x2="{x0 + w}" y2="{py:.2f}" stroke="{GRID}" stroke-width="0.9"/>')
        lines.append(f'<line x1="{x0 - 4.5}" y1="{py:.2f}" x2="{x0}" y2="{py:.2f}" stroke="{AXIS_INK}" stroke-width="1"/>')
        lines.append(
            f'<text x="{x0 - 8}" y="{py + 3.5:.2f}" text-anchor="end" fill="{TEXT_SEC}" font-family="{FONT_MONO}" font-size="10.2">{yfmt.format(yt)}</text>'
        )

    lines.append(
        f'<text x="{x0 + w / 2:.2f}" y="{y0 + h + 37}" text-anchor="middle" fill="{TEXT}" font-family="{FONT_SANS}" font-size="11.5" font-weight="600">{html.escape(xlabel)}</text>'
    )
    lines.append(
        f'<text x="{x0 - 48:.2f}" y="{y0 + h / 2:.2f}" text-anchor="middle" fill="{TEXT}" font-family="{FONT_SANS}" font-size="11.5" font-weight="600" transform="rotate(-90 {x0 - 48:.2f} {y0 + h / 2:.2f})">{html.escape(ylabel)}</text>'
    )
    return sx, sy


def generate_fig1_axial_temperatures() -> Path:
    spec = PWRCoreSpec()
    hot = solve_subchannel(spec, n_nodes=141, hot_channel=True)

    W, H = 1040, 565
    lines = _svg_header(
        W,
        H,
        "Figure 1. HPR1000 Hot-Channel Axial Temperature Profiles",
        f"Chopped-cosine axial power (F_dH = {spec.f_delta_h:.2f}, F_z = {spec.f_z:.2f}, q'_max = {hot.q_prime_w_m.max()/1000:.2f} kW/m) · Dittus–Boelter + Thom SNB + Fink (2000) UO2 k(T)",
    )

    # Left panel: Full temperature span (250 - 2150 C)
    sx1, sy1 = _draw_axes(
        lines,
        x0=78,
        y0=96,
        w=528,
        h=390,
        xlim=(0.0, 3.66),
        ylim=(250.0, 2150.0),
        xticks=[0.0, 0.6, 1.2, 1.83, 2.4, 3.0, 3.66],
        yticks=[300, 600, 900, 1200, 1500, 1800, 2100],
        xlabel="Axial Core Elevation z [m]",
        ylabel="Temperature [°C]",
    )
    lines.append(f'<text x="342" y="86" text-anchor="middle" fill="{TEXT}" font-family="{FONT_SANS}" font-size="11.5" font-weight="600">(a) Full Fuel-Rod to Coolant Temperature Envelope</text>')

    # T_sat horizontal dashed reference
    y_tsat1 = sy1(hot.t_sat_c)
    lines.append(f'<line x1="78" y1="{y_tsat1:.2f}" x2="606" y2="{y_tsat1:.2f}" stroke="{PRUSSIAN}" stroke-width="1.1" stroke-dasharray="5,4" opacity="0.7"/>')

    # Curves on Panel 1
    z_px = [sx1(v) for v in hot.z_m]
    lines.append(_polyline(z_px, [sy1(v) for v in hot.t_fuel_center_c], TERRACOTTA, 2.6))
    lines.append(_polyline(z_px, [sy1(v) for v in hot.t_fuel_surf_c], OCHRE, 2.0))
    lines.append(_polyline(z_px, [sy1(v) for v in hot.t_clad_inner_c], VIOLET, 1.8))
    lines.append(_polyline(z_px, [sy1(v) for v in hot.t_clad_outer_c], CRIMSON, 1.9))
    lines.append(_polyline(z_px, [sy1(v) for v in hot.t_bulk_c], PRUSSIAN, 2.3))

    # Peak T_cl callout
    i_peak = int(np.argmax(hot.t_fuel_center_c))
    px_p, py_p = sx1(hot.z_m[i_peak]), sy1(hot.t_fuel_center_c[i_peak])
    lines.append(f'<circle cx="{px_p:.2f}" cy="{py_p:.2f}" r="4.2" fill="{TERRACOTTA}" stroke="{PAPER}" stroke-width="1.5"/>')
    lines.append(f'<rect x="{px_p + 10:.2f}" y="{py_p - 22:.2f}" width="212" height="36" rx="3" fill="{PAPER}" fill-opacity="0.94" stroke="{OUTER_BORDER}" stroke-width="0.9"/>')
    lines.append(
        f'<text x="{px_p + 17:.2f}" y="{py_p - 7:.2f}" fill="{TERRACOTTA}" font-family="{FONT_MONO}" font-size="10.5" font-weight="700">Peak T_cl = {hot.max_fuel_centerline_c:.1f} °C</text>'
    )
    lines.append(
        f'<text x="{px_p + 17:.2f}" y="{py_p + 7:.2f}" fill="{TEXT_SEC}" font-family="{FONT_MONO}" font-size="9.5">Margin to 2800 °C melt: {2800 - hot.max_fuel_centerline_c:.0f} °C</text>'
    )

    # Legend box inside Panel 1 (top-left)
    lx, ly = 90, 108
    lines.append(f'<rect x="{lx}" y="{ly}" width="210" height="126" rx="4" fill="{CARD_BG}" stroke="{RULE}" stroke-width="0.9"/>')
    legend_items = [
        (TERRACOTTA, "T_cl(z)  UO2 Centerline", ""),
        (OCHRE, "T_fs(z)  UO2 Pellet Surface", ""),
        (VIOLET, "T_ci(z)  Cladding Inner", ""),
        (CRIMSON, "T_co(z)  Cladding Outer", ""),
        (PRUSSIAN, "T_b(z)   Bulk Coolant", ""),
        (PRUSSIAN, f"T_sat    {hot.t_sat_c:.2f} °C (15.5 MPa)", "5,4"),
    ]
    for idx, (col, lbl, dsh) in enumerate(legend_items):
        yy = ly + 17 + idx * 19
        da = f' stroke-dasharray="{dsh}"' if dsh else ""
        lines.append(f'<line x1="{lx + 10}" y1="{yy}" x2="{lx + 32}" y2="{yy}" stroke="{col}" stroke-width="2.2"{da}/>')
        lines.append(f'<text x="{lx + 40}" y="{yy + 3.5}" fill="{TEXT}" font-family="{FONT_MONO}" font-size="9.8">{lbl}</text>')

    # Right panel: Zoomed Cladding & Coolant Region (285 - 418 C) showing ONB & Thom SNB
    sx2, sy2 = _draw_axes(
        lines,
        x0=688,
        y0=96,
        w=322,
        h=390,
        xlim=(0.0, 3.66),
        ylim=(285.0, 418.0),
        xticks=[0.0, 1.0, 2.0, 3.0, 3.66],
        yticks=[290, 310, 330, 345, 360, 380, 400],
        xlabel="Axial Core Elevation z [m]",
        ylabel="Cladding & Coolant Zoom [°C]",
    )
    lines.append(f'<text x="849" y="86" text-anchor="middle" fill="{TEXT}" font-family="{FONT_SANS}" font-size="11.5" font-weight="600">(b) Cladding &amp; Subcooled Boiling Detail</text>')

    # Shade SNB region where boiling_flag >= 1
    if hot.onb_elevation_m is not None:
        x_onb = sx2(hot.onb_elevation_m)
        lines.append(f'<rect x="{x_onb:.2f}" y="97" width="{688 + 322 - x_onb:.2f}" height="388" fill="{CRIMSON}" opacity="0.055"/>')
        lines.append(f'<line x1="{x_onb:.2f}" y1="96" x2="{x_onb:.2f}" y2="486" stroke="{CRIMSON}" stroke-width="1.2" stroke-dasharray="4,3"/>')
        lines.append(f'<text x="1002" y="114" text-anchor="end" fill="{CRIMSON}" font-family="{FONT_MONO}" font-size="9.8" font-weight="700">ONB z = {hot.onb_elevation_m:.2f} m</text>')
        lines.append(f'<text x="1002" y="128" text-anchor="end" fill="{TEXT_SEC}" font-family="{FONT_MONO}" font-size="9.2">Thom Subcooled</text>')
        lines.append(f'<text x="1002" y="140" text-anchor="end" fill="{TEXT_SEC}" font-family="{FONT_MONO}" font-size="9.2">Nucleate Boiling</text>')

    y_tsat2 = sy2(hot.t_sat_c)
    lines.append(f'<line x1="688" y1="{y_tsat2:.2f}" x2="1010" y2="{y_tsat2:.2f}" stroke="{PRUSSIAN}" stroke-width="1.2" stroke-dasharray="5,4"/>')
    lines.append(f'<text x="695" y="{y_tsat2 - 5:.2f}" fill="{PRUSSIAN}" font-family="{FONT_MONO}" font-size="9.6" font-weight="600">T_sat = {hot.t_sat_c:.2f} °C</text>')

    z_px2 = [sx2(v) for v in hot.z_m]
    lines.append(_polyline(z_px2, [sy2(v) for v in hot.t_clad_inner_c], VIOLET, 2.2))
    lines.append(_polyline(z_px2, [sy2(v) for v in hot.t_clad_outer_c], CRIMSON, 2.3))
    lines.append(_polyline(z_px2, [sy2(v) for v in hot.t_bulk_c], PRUSSIAN, 2.4))

    lines.append(f'<text x="{sx2(1.83):.2f}" y="{sy2(hot.t_clad_inner_c[i_peak]) - 9:.2f}" text-anchor="middle" fill="{VIOLET}" font-family="{FONT_MONO}" font-size="9.8" font-weight="600">T_ci,max = {hot.t_clad_inner_c.max():.1f} °C</text>')
    lines.append(f'<text x="{sx2(2.68):.2f}" y="{sy2(hot.t_clad_outer_c.max()) - 9:.2f}" text-anchor="middle" fill="{CRIMSON}" font-family="{FONT_MONO}" font-size="9.8" font-weight="600">T_co,max = {hot.max_clad_outer_c:.1f} °C</text>')
    lines.append(f'<text x="{sx2(3.12):.2f}" y="{sy2(hot.t_bulk_c[-1]) + 17:.2f}" text-anchor="middle" fill="{PRUSSIAN}" font-family="{FONT_MONO}" font-size="9.8" font-weight="600">T_out = {hot.t_bulk_c[-1]:.1f} °C</text>')

    lines.append("</svg>")
    out = OUT_DIR / "01-axial-temperature-profiles.svg"
    out.write_text("\n".join(lines), encoding="utf-8")
    return out


def generate_fig2_radial_fuel_pin() -> Path:
    spec = PWRCoreSpec()
    hot = solve_subchannel(spec, n_nodes=141, hot_channel=True)
    rad = compute_radial_pin_profile(hot)

    W, H = 1040, 550
    lines = _svg_header(
        W,
        H,
        "Figure 2. Radial Fuel Pin Temperature Profile & Thermal Resistance Stack",
        f"Hot-pin peak elevation z = {rad.z_elevation_m:.2f} m (q' = {rad.q_prime_w_m/1000:.2f} kW/m) · UO2 Pellet → He Gap → Zircaloy-4 → Pressurized H2O",
    )

    # Left panel: Radial T(r) profile from 0 to 6.3 mm
    r_max_mm = 0.5 * spec.pitch_m * 1000.0
    sx, sy = _draw_axes(
        lines,
        x0=78,
        y0=94,
        w=588,
        h=376,
        xlim=(0.0, r_max_mm),
        ylim=(250.0, 2150.0),
        xticks=[0.0, 1.0, 2.0, 3.0, 4.095, 4.75, 5.5, 6.3],
        yticks=[300, 600, 900, 1200, 1500, 1800, 2100],
        xlabel="Radial Position r [mm]   (r_f = 4.095 mm, r_ci = 4.180 mm, r_co = 4.750 mm)",
        ylabel="Temperature T(r) [°C]",
        xfmt="{:.2f}",
    )

    rf_mm = spec.r_fuel_m * 1000.0
    rci_mm = spec.r_ci_m * 1000.0
    rco_mm = spec.r_co_m * 1000.0

    # Restrained archival material zone tints
    zones = [
        (0.0, rf_mm, TERRACOTTA, 0.055, "UO2 Fuel Pellet"),
        (rf_mm, rci_mm, CRIMSON, 0.14, "He Gap"),
        (rci_mm, rco_mm, STEEL, 0.11, "Zr-4"),
        (rco_mm, r_max_mm, PRUSSIAN, 0.06, "Pressurized H2O"),
    ]
    for z0, z1, col, op, lbl in zones:
        xz0, xz1 = sx(z0), sx(z1)
        lines.append(f'<rect x="{xz0:.2f}" y="95" width="{xz1 - xz0:.2f}" height="374" fill="{col}" opacity="{op}"/>')
        lines.append(f'<line x1="{xz1:.2f}" y1="94" x2="{xz1:.2f}" y2="470" stroke="{col}" stroke-width="0.95" stroke-dasharray="3,3" opacity="0.65"/>')
        if (xz1 - xz0) > 46:
            lines.append(f'<text x="{0.5*(xz0+xz1):.2f}" y="114" text-anchor="middle" fill="{col}" font-family="{FONT_SANS}" font-size="10.8" font-weight="600">{lbl}</text>')

    # Temperature curve
    lines.append(_polyline([sx(r) for r in rad.r_mm], [sy(t) for t in rad.temp_c], TERRACOTTA, 2.8))

    # Key interface dots & annotations
    pts = [
        (0.0, rad.t_fuel_center_c, TERRACOTTA, f"T_cl = {rad.t_fuel_center_c:.0f} °C", 12, -3, "start"),
        (rf_mm, rad.t_fuel_surf_c, OCHRE, f"T_fs = {rad.t_fuel_surf_c:.0f} °C", -112, -14, "start"),
        (rci_mm, rad.t_clad_inner_c, VIOLET, f"T_ci = {rad.t_clad_inner_c:.0f} °C", 10, -21, "start"),
        (rco_mm, rad.t_clad_outer_c, CRIMSON, f"T_co = {rad.t_clad_outer_c:.1f} °C", 10, -11, "start"),
        (r_max_mm - 0.15, rad.t_bulk_c, PRUSSIAN, f"T_b = {rad.t_bulk_c:.1f} °C", 6, 10, "end"),
    ]
    for r_v, t_v, col, label, dx, dy, anc in pts:
        px, py = sx(r_v), sy(t_v)
        lines.append(f'<circle cx="{px:.2f}" cy="{py:.2f}" r="4.2" fill="{col}" stroke="{PAPER}" stroke-width="1.4"/>')
        lines.append(f'<text x="{px + dx:.2f}" y="{py + dy:.2f}" text-anchor="{anc}" fill="{col}" font-family="{FONT_MONO}" font-size="10.2" font-weight="700">{label}</text>')

    # Right panel: Engineering Cross-Section + Thermal Drop Breakdown Card
    cx, cy = 855, 226
    lines.append(f'<rect x="700" y="94" width="310" height="376" rx="4" fill="{CARD_BG}" stroke="{RULE}" stroke-width="1"/>')
    lines.append(f'<text x="855" y="118" text-anchor="middle" fill="{TEXT}" font-family="{FONT_SANS}" font-size="12" font-weight="600">17×17 Unit-Cell Cross-Section</text>')

    # Archival terracotta-to-parchment radial thermal gradient
    lines.append("<defs>")
    lines.append('  <radialGradient id="uo2Archival" cx="50%" cy="50%" r="50%">')
    lines.append('    <stop offset="0%" stop-color="#F6DFC6"/>')
    lines.append('    <stop offset="45%" stop-color="#D97E4A"/>')
    lines.append('    <stop offset="82%" stop-color="#B44B1E"/>')
    lines.append('    <stop offset="100%" stop-color="#9A3412"/>')
    lines.append("  </radialGradient>")
    lines.append("</defs>")

    # Coolant square unit cell
    lines.append(f'<rect x="{cx - 88}" y="{cy - 88}" width="176" height="176" rx="8" fill="#EBF2F7" stroke="{PRUSSIAN}" stroke-width="1.2" stroke-dasharray="4,3"/>')
    # Cladding ring (steel slate)
    lines.append(f'<circle cx="{cx}" cy="{cy}" r="70" fill="#94A3B8" stroke="{STEEL}" stroke-width="1.5"/>')
    # He gap crisp light architectural ring
    lines.append(f'<circle cx="{cx}" cy="{cy}" r="59" fill="{PAPER}" stroke="{CRIMSON}" stroke-width="1.1"/>')
    # UO2 ceramic pellet
    lines.append(f'<circle cx="{cx}" cy="{cy}" r="54" fill="url(#uo2Archival)" stroke="{TERRACOTTA}" stroke-width="0.9"/>')
    lines.append(f'<text x="{cx}" y="{cy + 4}" text-anchor="middle" fill="{TEXT}" font-family="{FONT_MONO}" font-size="11" font-weight="700">{rad.t_fuel_center_c:.0f} °C</text>')

    # Breakdown table inside right panel
    dt_fuel = rad.t_fuel_center_c - rad.t_fuel_surf_c
    dt_gap = rad.t_fuel_surf_c - rad.t_clad_inner_c
    dt_clad = rad.t_clad_inner_c - rad.t_clad_outer_c
    dt_conv = rad.t_clad_outer_c - rad.t_bulk_c
    dt_tot = rad.t_fuel_center_c - rad.t_bulk_c

    rows = [
        ("UO2 Pellet Conduction", dt_fuel, TERRACOTTA),
        ("He Gap (h = 6000 W/m²K)", dt_gap, CRIMSON),
        ("Zircaloy-4 Cladding", dt_clad, STEEL),
        ("Coolant Film (Thom SNB)", dt_conv, PRUSSIAN),
    ]
    y_tab = 350
    lines.append(f'<text x="716" y="{y_tab - 11}" fill="{MUTED}" font-family="{FONT_MONO}" font-size="9.5" font-weight="700">LAYER ΔT BREAKDOWN (TOTAL {dt_tot:.0f} °C)</text>')
    for idx, (lbl, dt_v, col) in enumerate(rows):
        yy = y_tab + idx * 27
        pct = 100.0 * dt_v / dt_tot
        bar_w = max(4.0, 2.74 * pct)
        lines.append(f'<text x="716" y="{yy + 4}" fill="{TEXT}" font-family="{FONT_SANS}" font-size="10.2">{lbl}</text>')
        lines.append(f'<text x="994" y="{yy + 4}" text-anchor="end" fill="{col}" font-family="{FONT_MONO}" font-size="10" font-weight="700">{dt_v:.1f} °C ({pct:.1f}%)</text>')
        lines.append(f'<rect x="716" y="{yy + 9}" width="278" height="4.5" rx="2" fill="{GRID}"/>')
        lines.append(f'<rect x="716" y="{yy + 9}" width="{bar_w:.1f}" height="4.5" rx="2" fill="{col}"/>')

    lines.append("</svg>")
    out = OUT_DIR / "02-radial-fuel-pin-profile.svg"
    out.write_text("\n".join(lines), encoding="utf-8")
    return out


def generate_fig3_chf_and_dnbr() -> Path:
    spec = PWRCoreSpec()
    hot = solve_subchannel(spec, n_nodes=141, hot_channel=True)
    d = evaluate_dnbr(hot)

    W, H = 1040, 565
    lines = _svg_header(
        W,
        H,
        "Figure 3. W-3 Critical Heat Flux (CHF) & DNBR Core Safety Margin",
        f"Tong (1967) non-uniform F-factor shifts MDNBR = {d.mdnbr:.3f} above midplane to z = {d.mdnbr_elevation_m:.2f} m (z/H = {d.mdnbr_rel_height:.2f}) vs 1.30 design limit",
    )

    # Left Panel: Local heat flux vs W-3 EU & NU CHF [MW/m^2]
    sx1, sy1 = _draw_axes(
        lines,
        x0=78,
        y0=96,
        w=432,
        h=390,
        xlim=(0.0, 3.66),
        ylim=(0.0, 6.0),
        xticks=[0.0, 0.9, 1.83, 2.7, 3.66],
        yticks=[0, 1, 2, 3, 4, 5, 6],
        xlabel="Axial Core Elevation z [m]",
        ylabel="Heat Flux q'' [MW/m²]",
    )
    lines.append(f'<text x="294" y="86" text-anchor="middle" fill="{TEXT}" font-family="{FONT_SANS}" font-size="11.5" font-weight="600">(a) Local Heat Flux vs W-3 Critical Heat Flux</text>')

    # Midplane marker
    x_mid1 = sx1(1.83)
    lines.append(f'<line x1="{x_mid1:.2f}" y1="96" x2="{x_mid1:.2f}" y2="486" stroke="{MUTED}" stroke-width="1" stroke-dasharray="3,4" opacity="0.75"/>')
    lines.append(f'<text x="{x_mid1:.2f}" y="478" text-anchor="middle" fill="{MUTED}" font-family="{FONT_MONO}" font-size="9.2">Midplane z/H = 0.50</text>')

    # MDNBR vertical marker
    x_md1 = sx1(d.mdnbr_elevation_m)
    lines.append(f'<line x1="{x_md1:.2f}" y1="96" x2="{x_md1:.2f}" y2="486" stroke="{PINE}" stroke-width="1.2" stroke-dasharray="5,3"/>')

    z_px1 = [sx1(v) for v in d.z_m]
    lines.append(_polyline(z_px1, [sy1(min(v / 1e6, 5.95)) for v in d.q_chf_eu_w_m2], VIOLET, 1.8, "6,4"))
    lines.append(_polyline(z_px1, [sy1(min(v / 1e6, 5.95)) for v in d.q_chf_nu_w_m2], PRUSSIAN, 2.5))
    lines.append(_polyline(z_px1, [sy1(v / 1e6) for v in d.q_flux_w_m2], TERRACOTTA, 2.6))

    # Minimum gap segment between q'' and q''_CHF_NU at z_MDNBR
    y_q_at_md = sy1(d.q_flux_w_m2[d.mdnbr_index] / 1e6)
    y_chf_at_md = sy1(d.q_chf_nu_w_m2[d.mdnbr_index] / 1e6)
    lines.append(f'<line x1="{x_md1:.2f}" y1="{y_q_at_md:.2f}" x2="{x_md1:.2f}" y2="{y_chf_at_md:.2f}" stroke="{PINE}" stroke-width="2.4"/>')
    lines.append(f'<circle cx="{x_md1:.2f}" cy="{y_q_at_md:.2f}" r="3.8" fill="{TERRACOTTA}" stroke="{PAPER}" stroke-width="1.3"/>')
    lines.append(f'<circle cx="{x_md1:.2f}" cy="{y_chf_at_md:.2f}" r="3.8" fill="{PRUSSIAN}" stroke="{PAPER}" stroke-width="1.3"/>')

    # Legend Panel 1
    lines.append(f'<rect x="268" y="108" width="230" height="72" rx="4" fill="{CARD_BG}" stroke="{RULE}" stroke-width="0.9"/>')
    for idx, (col, lbl, dsh) in enumerate([
        (VIOLET, "q''_CHF,EU (W-3 Uniform)", "6,4"),
        (PRUSSIAN, "q''_CHF,NU (Tong F-Factor)", ""),
        (TERRACOTTA, "q''(z) Local Hot-Rod Flux", ""),
    ]):
        yy = 124 + idx * 20
        da = f' stroke-dasharray="{dsh}"' if dsh else ""
        lines.append(f'<line x1="278" y1="{yy}" x2="302" y2="{yy}" stroke="{col}" stroke-width="2.2"{da}/>')
        lines.append(f'<text x="310" y="{yy + 3.5}" fill="{TEXT}" font-family="{FONT_MONO}" font-size="9.8">{lbl}</text>')

    # Right Panel: Axial DNBR(z) & Safety Limit
    sx2, sy2 = _draw_axes(
        lines,
        x0=582,
        y0=96,
        w=428,
        h=390,
        xlim=(0.0, 3.66),
        ylim=(0.0, 8.0),
        xticks=[0.0, 0.9, 1.83, 2.7, 3.66],
        yticks=[0, 1, 1.3, 2, 3, 4, 5, 6, 7, 8],
        xlabel="Axial Core Elevation z [m]",
        ylabel="Departure from Nucleate Boiling Ratio (DNBR)",
        yfmt="{:.1f}",
    )
    lines.append(f'<text x="796" y="86" text-anchor="middle" fill="{TEXT}" font-family="{FONT_SANS}" font-size="11.5" font-weight="600">(b) Axial DNBR(z) Margin &amp; Upper-Core Shift</text>')

    # Shaded DNB Breach Zone (< 1.30)
    y_lim = sy2(DNBR_DESIGN_LIMIT)
    lines.append(f'<rect x="583" y="{y_lim:.2f}" width="426" height="{486 - y_lim:.2f}" fill="{CRIMSON}" opacity="0.09"/>')
    lines.append(f'<line x1="582" y1="{y_lim:.2f}" x2="1010" y2="{y_lim:.2f}" stroke="{CRIMSON}" stroke-width="1.8" stroke-dasharray="6,4"/>')
    lines.append(f'<text x="592" y="{y_lim + 16:.2f}" fill="{CRIMSON}" font-family="{FONT_MONO}" font-size="10" font-weight="700">NRC / NNSA DNB DESIGN LIMIT = 1.30</text>')

    # Midplane vertical line
    x_mid2 = sx2(1.83)
    lines.append(f'<line x1="{x_mid2:.2f}" y1="96" x2="{x_mid2:.2f}" y2="486" stroke="{MUTED}" stroke-width="1" stroke-dasharray="3,4" opacity="0.75"/>')

    # Clipped DNBR curve for clean plotting up to 8.0
    mask = d.dnbr <= 8.5
    z_d = d.z_m[mask]
    dnbr_c = np.minimum(d.dnbr[mask], 8.0)
    lines.append(_polyline([sx2(v) for v in z_d], [sy2(v) for v in dnbr_c], PRUSSIAN, 2.8))

    # MDNBR marker & callout box
    px_m, py_m = sx2(d.mdnbr_elevation_m), sy2(d.mdnbr)
    lines.append(f'<circle cx="{px_m:.2f}" cy="{py_m:.2f}" r="5.5" fill="{PINE}" stroke="{PAPER}" stroke-width="2"/>')
    box_x = px_m - 178
    box_y = py_m - 106
    lines.append(f'<rect x="{box_x:.2f}" y="{box_y:.2f}" width="218" height="72" rx="4" fill="{PAPER}" stroke="{PINE}" stroke-width="1.2"/>')
    lines.append(f'<text x="{box_x + 12:.2f}" y="{box_y + 20:.2f}" fill="{PINE}" font-family="{FONT_MONO}" font-size="11" font-weight="700">MDNBR = {d.mdnbr:.3f} (NOMINAL)</text>')
    lines.append(f'<text x="{box_x + 12:.2f}" y="{box_y + 38:.2f}" fill="{TEXT}" font-family="{FONT_MONO}" font-size="9.8">Elevation: z = {d.mdnbr_elevation_m:.2f} m (z/H = {d.mdnbr_rel_height:.2f})</text>')
    lines.append(f'<text x="{box_x + 12:.2f}" y="{box_y + 54:.2f}" fill="{TEXT_SEC}" font-family="{FONT_MONO}" font-size="9.6">Tong F = {d.tong_f_factor[d.mdnbr_index]:.3f} · Shift +{d.mdnbr_elevation_m - 1.83:.2f} m</text>')
    lines.append(f'<line x1="{px_m - 24:.2f}" y1="{box_y + 72:.2f}" x2="{px_m:.2f}" y2="{py_m - 7:.2f}" stroke="{PINE}" stroke-width="1.2"/>')

    lines.append("</svg>")
    out = OUT_DIR / "03-chf-and-dnbr-margin.svg"
    out.write_text("\n".join(lines), encoding="utf-8")
    return out


def generate_fig4_lofa_transient() -> Path:
    spec = PWRCoreSpec()
    tr_scram = simulate_lofa_transient(
        spec,
        TransientConfig(t_end_s=50.0, dt_s=0.25, t_lofa_s=2.0, scram_enabled=True, n_axial_nodes=51),
    )
    tr_atws = simulate_lofa_transient(
        spec,
        TransientConfig(t_end_s=50.0, dt_s=0.25, t_lofa_s=2.0, scram_enabled=False, n_axial_nodes=51),
    )

    W, H = 1040, 650
    lines = _svg_header(
        W,
        H,
        "Figure 4. Loss-of-Flow Accident (LOFA) Pump Coastdown & SCRAM Transient",
        "RCP flywheel coastdown (τ_p = 11 s) + UO2 thermal inertia (τ_f = 3.81 s) + ANSI/ANS-5.1 decay heat · Auto-SCRAM (solid) vs ATWS (dashed)",
    )

    # Panel A (Top-Left): Flow, Nuclear Power & Lagged Surface Heat Flux (%)
    sx1, sy1 = _draw_axes(
        lines, 78, 96, 424, 216, (0, 50), (0, 110),
        [0, 10, 20, 30, 40, 50], [0, 25, 50, 75, 100],
        "Time t [s]", "Normalized Value [%]",
    )
    lines.append(f'<text x="290" y="86" text-anchor="middle" fill="{TEXT}" font-family="{FONT_SANS}" font-size="11.2" font-weight="600">(a) RCP Flow Coastdown &amp; Fuel Thermal Inertia</text>')
    t_px1 = [sx1(v) for v in tr_scram.t_s]
    lines.append(_polyline(t_px1, [sy1(v * 100) for v in tr_scram.flow_frac], PRUSSIAN, 2.4))
    lines.append(_polyline(t_px1, [sy1(v * 100) for v in tr_scram.nuclear_power_frac], OCHRE, 2.0, "5,3"))
    lines.append(_polyline(t_px1, [sy1(v * 100) for v in tr_scram.surface_heat_frac], TERRACOTTA, 2.4))
    lines.append(f'<rect x="278" y="106" width="214" height="66" rx="4" fill="{CARD_BG}" stroke="{RULE}" stroke-width="0.9"/>')
    for idx, (c, l, dsh) in enumerate([
        (PRUSSIAN, "RCP Flow m_dot(t)/m_0", ""),
        (OCHRE, "Nuclear Power P_nuc(t)", "5,3"),
        (TERRACOTTA, "Pin Surface Flux q''(t)", ""),
    ]):
        yy = 121 + idx * 18
        da = f' stroke-dasharray="{dsh}"' if dsh else ""
        lines.append(f'<line x1="288" y1="{yy}" x2="310" y2="{yy}" stroke="{c}" stroke-width="2.1"{da}/>')
        lines.append(f'<text x="318" y="{yy + 3.5}" fill="{TEXT}" font-family="{FONT_MONO}" font-size="9.6">{l}</text>')

    # Panel B (Top-Right): Hot-Channel MDNBR(t)
    sx2, sy2 = _draw_axes(
        lines, 582, 96, 428, 216, (0, 50), (0, 8.0),
        [0, 10, 20, 30, 40, 50], [0, 1.3, 2.5, 4.0, 6.0, 8.0],
        "Time t [s]", "Hot-Channel MDNBR(t)", yfmt="{:.1f}",
    )
    lines.append(f'<text x="796" y="86" text-anchor="middle" fill="{TEXT}" font-family="{FONT_SANS}" font-size="11.2" font-weight="600">(b) MDNBR Safety Margin Evolution (1.30 Limit)</text>')
    y_lim = sy2(DNBR_DESIGN_LIMIT)
    lines.append(f'<rect x="583" y="{y_lim:.2f}" width="426" height="{312 - y_lim:.2f}" fill="{CRIMSON}" opacity="0.09"/>')
    lines.append(f'<line x1="582" y1="{y_lim:.2f}" x2="1010" y2="{y_lim:.2f}" stroke="{CRIMSON}" stroke-width="1.5" stroke-dasharray="5,3"/>')
    t_px2 = [sx2(v) for v in tr_scram.t_s]
    lines.append(_polyline(t_px2, [sy2(min(v, 8.0)) for v in tr_scram.mdnbr], PINE, 2.6))
    lines.append(_polyline(t_px2, [sy2(min(v, 8.0)) for v in tr_atws.mdnbr], CRIMSON, 2.1, "6,4"))
    px_dip, py_dip = sx2(tr_scram.t_min_mdnbr_s), sy2(tr_scram.min_mdnbr)
    lines.append(f'<circle cx="{px_dip:.2f}" cy="{py_dip:.2f}" r="4.2" fill="{PINE}" stroke="{PAPER}" stroke-width="1.4"/>')
    lines.append(f'<text x="{px_dip + 9:.2f}" y="{py_dip + 4:.2f}" fill="{PINE}" font-family="{FONT_MONO}" font-size="9.8" font-weight="700">Min {tr_scram.min_mdnbr:.2f} @ {tr_scram.t_min_mdnbr_s:.1f} s</text>')
    lines.append(f'<text x="{sx2(31):.2f}" y="{sy2(0.50):.2f}" fill="{CRIMSON}" font-family="{FONT_MONO}" font-size="9.8" font-weight="700">ATWS DNB Breach</text>')

    # Panel C (Bottom-Left): Peak Fuel Centerline Temperature
    sx3, sy3 = _draw_axes(
        lines, 78, 378, 424, 216, (0, 50), (300, 2200),
        [0, 10, 20, 30, 40, 50], [400, 800, 1200, 1600, 2000],
        "Time t [s]", "Peak UO2 Centerline [°C]",
    )
    lines.append(f'<text x="290" y="368" text-anchor="middle" fill="{TEXT}" font-family="{FONT_SANS}" font-size="11.2" font-weight="600">(c) Hot-Pin Peak UO2 Centerline Temperature</text>')
    t_px3 = [sx3(v) for v in tr_scram.t_s]
    lines.append(_polyline(t_px3, [sy3(v) for v in tr_scram.peak_fuel_c], TERRACOTTA, 2.5))
    lines.append(_polyline(t_px3, [sy3(min(v, 2200)) for v in tr_atws.peak_fuel_c], CRIMSON, 2.0, "6,4"))
    lines.append(f'<text x="{sx3(22):.2f}" y="{sy3(670):.2f}" fill="{TERRACOTTA}" font-family="{FONT_MONO}" font-size="9.8" font-weight="600">LOFA + SCRAM Cooldown</text>')
    lines.append(f'<text x="{sx3(24):.2f}" y="{sy3(2040):.2f}" fill="{CRIMSON}" font-family="{FONT_MONO}" font-size="9.8" font-weight="600">ATWS (No SCRAM)</text>')

    # Panel D (Bottom-Right): Peak Cladding Temperature (PCT) vs 10 CFR 50.46 1204 C Limit
    sx4, sy4 = _draw_axes(
        lines, 582, 378, 428, 216, (0, 50), (250, 1750),
        [0, 10, 20, 30, 40, 50], [300, 600, 900, 1204, 1500],
        "Time t [s]", "Peak Cladding Temp PCT [°C]",
    )
    lines.append(f'<text x="796" y="368" text-anchor="middle" fill="{TEXT}" font-family="{FONT_SANS}" font-size="11.2" font-weight="600">(d) Peak Cladding Temperature vs 10 CFR 50.46 Limit</text>')
    y_pct = sy4(PCT_ECC_LIMIT_C)
    lines.append(f'<rect x="583" y="379" width="426" height="{y_pct - 379:.2f}" fill="{CRIMSON}" opacity="0.08"/>')
    lines.append(f'<line x1="582" y1="{y_pct:.2f}" x2="1010" y2="{y_pct:.2f}" stroke="{CRIMSON}" stroke-width="1.5" stroke-dasharray="5,3"/>')
    lines.append(f'<text x="592" y="{y_pct - 6:.2f}" fill="{CRIMSON}" font-family="{FONT_MONO}" font-size="9.6" font-weight="700">10 CFR 50.46 PCT LIMIT = 1204 °C</text>')

    t_px4 = [sx4(v) for v in tr_scram.t_s]
    lines.append(_polyline(t_px4, [sy4(v) for v in tr_scram.peak_clad_c], PRUSSIAN, 2.6))
    lines.append(_polyline(t_px4, [sy4(min(v, 1740)) for v in tr_atws.peak_clad_c], CRIMSON, 2.2, "6,4"))
    lines.append(f'<text x="{sx4(25):.2f}" y="{sy4(465):.2f}" fill="{PRUSSIAN}" font-family="{FONT_MONO}" font-size="9.8" font-weight="700">LOFA+SCRAM: Max PCT = {tr_scram.max_pct_c:.0f} °C</text>')
    lines.append(f'<text x="{sx4(25):.2f}" y="{sy4(1470):.2f}" fill="{CRIMSON}" font-family="{FONT_MONO}" font-size="9.8" font-weight="700">ATWS Film Boiling: {tr_atws.max_pct_c:.0f} °C</text>')

    lines.append("</svg>")
    out = OUT_DIR / "04-lofa-scram-transient.svg"
    out.write_text("\n".join(lines), encoding="utf-8")
    return out


def _mdnbr_band_style(val: float) -> Tuple[str, float]:
    """Archival contour-map tint for MDNBR zones on crisp white paper."""
    if val < 1.0:
        return ("#B91C1C", 0.30)
    if val < 1.30:
        return ("#DC2626", 0.17)
    if val < 1.60:
        return ("#B45309", 0.15)
    if val < 2.20:
        return ("#1F6E5C", 0.14)
    if val < 3.00:
        return ("#123B5D", 0.12)
    return ("#123B5D", 0.22)


def generate_fig5_operating_envelope() -> Path:
    spec = PWRCoreSpec()
    p_grid = np.linspace(45.0, 145.0, 41)
    f_grid = np.linspace(40.0, 120.0, 33)
    p_grid, f_grid, mdnbr_map, tcl_map = compute_operating_envelope(
        spec, power_pct_grid=p_grid, flow_pct_grid=f_grid, n_nodes=45
    )

    W, H = 1040, 565
    lines = _svg_header(
        W,
        H,
        "Figure 5. PWR Core Power-vs-Flow Safe Operating Envelope",
        "2D W-3 MDNBR & Peak UO2 Centerline safety boundary sweep across Power (45–145%) and Primary Flow (40–120%) at 15.5 MPa",
    )

    x0, y0, pw, ph = 86, 94, 650, 390
    sx, sy = _draw_axes(
        lines,
        x0=x0,
        y0=y0,
        w=pw,
        h=ph,
        xlim=(45.0, 145.0),
        ylim=(40.0, 120.0),
        xticks=[50, 60, 70, 80, 90, 100, 110, 120, 130, 140],
        yticks=[40, 50, 60, 70, 80, 90, 100, 110, 120],
        xlabel="Core Thermal Power [% of 3050 MWth]",
        ylabel="Primary Coolant Flow Rate [% of Nominal]",
    )

    # Render archival safety zone tiles
    dp = p_grid[1] - p_grid[0]
    df = f_grid[1] - f_grid[0]
    for j in range(len(f_grid) - 1):
        for i in range(len(p_grid) - 1):
            val = 0.25 * (
                mdnbr_map[j, i] + mdnbr_map[j, i + 1] + mdnbr_map[j + 1, i] + mdnbr_map[j + 1, i + 1]
            )
            rx = sx(p_grid[i])
            ry = sy(f_grid[j + 1])
            rw = sx(p_grid[i] + dp) - rx + 0.5
            rh = sy(f_grid[j]) - ry + 0.5
            col, op = _mdnbr_band_style(val)
            lines.append(f'<rect x="{rx:.2f}" y="{ry:.2f}" width="{rw:.2f}" height="{rh:.2f}" fill="{col}" opacity="{op:.2f}"/>')

    # Re-stroke plot border cleanly over tiles
    lines.append(f'<rect x="{x0}" y="{y0}" width="{pw}" height="{ph}" fill="none" stroke="{AXIS_INK}" stroke-width="1.1"/>')

    # Extract smooth iso-contours for MDNBR = 1.30, 1.60, 2.20 and T_cl = 2800 C
    def extract_power_boundary(field: np.ndarray, threshold: float, increasing: bool = False) -> Tuple[List[float], List[float]]:
        xs, ys = [], []
        for j, fv in enumerate(f_grid):
            row = field[j, :]
            for i in range(len(p_grid) - 1):
                v0, v1 = row[i], row[i + 1]
                crossed = (v0 <= threshold <= v1) if increasing else (v0 >= threshold >= v1)
                if crossed and abs(v1 - v0) > 1e-9:
                    frac = (threshold - v0) / (v1 - v0)
                    p_star = p_grid[i] + frac * (p_grid[i + 1] - p_grid[i])
                    xs.append(sx(p_star))
                    ys.append(sy(fv))
                    break
        return xs, ys

    for thresh, col, w_line, dsh in [
        (1.30, CRIMSON, 2.8, ""),
        (1.60, TERRACOTTA, 2.0, "6,4"),
        (2.20, PRUSSIAN, 1.9, "4,4"),
    ]:
        cx_pts, cy_pts = extract_power_boundary(mdnbr_map, thresh, increasing=False)
        if len(cx_pts) > 1:
            lines.append(_polyline(cx_pts, cy_pts, col, w_line, dsh))

    # Fuel melt limit T_cl = 2800 C contour
    tx_pts, ty_pts = extract_power_boundary(tcl_map, 2800.0, increasing=True)
    if len(tx_pts) > 1:
        lines.append(_polyline(tx_pts, ty_pts, VIOLET, 2.3, "8,3"))

    # Nominal HPR1000 Operating Point (100%, 100%)
    x_nom, y_nom = sx(100.0), sy(100.0)
    lines.append(f'<line x1="{x_nom:.2f}" y1="{y0}" x2="{x_nom:.2f}" y2="{y0 + ph}" stroke="{AXIS_INK}" stroke-width="0.9" stroke-dasharray="3,4" opacity="0.4"/>')
    lines.append(f'<line x1="{x0}" y1="{y_nom:.2f}" x2="{x0 + pw}" y2="{y_nom:.2f}" stroke="{AXIS_INK}" stroke-width="0.9" stroke-dasharray="3,4" opacity="0.4"/>')
    lines.append(f'<circle cx="{x_nom:.2f}" cy="{y_nom:.2f}" r="6.5" fill="{PINE}" stroke="{PAPER}" stroke-width="2"/>')
    lines.append(f'<rect x="{x_nom - 148:.2f}" y="{y_nom - 44:.2f}" width="138" height="34" rx="4" fill="{PAPER}" stroke="{PINE}" stroke-width="1.1"/>')
    lines.append(f'<text x="{x_nom - 140:.2f}" y="{y_nom - 29:.2f}" fill="{PINE}" font-family="{FONT_MONO}" font-size="9.8" font-weight="700">HPR1000 NOMINAL</text>')
    lines.append(f'<text x="{x_nom - 140:.2f}" y="{y_nom - 16:.2f}" fill="{TEXT}" font-family="{FONT_MONO}" font-size="9.3">100% P, 100% Flow</text>')

    # Overlay LOFA + SCRAM Trajectory (Flow vs Surface Heat Flux)
    tr_scram = simulate_lofa_transient(
        spec, TransientConfig(t_end_s=20.0, dt_s=0.4, t_lofa_s=2.0, scram_enabled=True, n_axial_nodes=41)
    )
    traj_pts = [
        (sx(q * 100.0), sy(f * 100.0))
        for q, f in zip(tr_scram.surface_heat_frac, tr_scram.flow_frac)
        if 45.0 <= q * 100.0 <= 145.0 and 40.0 <= f * 100.0 <= 120.0
    ]
    if len(traj_pts) > 1:
        lines.append(_polyline([p[0] for p in traj_pts], [p[1] for p in traj_pts], AXIS_INK, 2.3, "3,2"))
        lines.append(f'<circle cx="{traj_pts[-1][0]:.2f}" cy="{traj_pts[-1][1]:.2f}" r="3.5" fill="{AXIS_INK}"/>')
        lines.append(f'<rect x="{traj_pts[-1][0] + 6:.2f}" y="{traj_pts[-1][1] - 15:.2f}" width="108" height="17" rx="3" fill="{PAPER}" fill-opacity="0.92" stroke="{OUTER_BORDER}" stroke-width="0.8"/>')
        lines.append(f'<text x="{traj_pts[-1][0] + 11:.2f}" y="{traj_pts[-1][1] - 3.5:.2f}" fill="{AXIS_INK}" font-family="{FONT_MONO}" font-size="9.2" font-weight="700">LOFA + SCRAM Path</text>')

    # Right Side Legend & Safety Regions Panel
    lx = 762
    lines.append(f'<rect x="{lx}" y="94" width="248" height="390" rx="4" fill="{CARD_BG}" stroke="{RULE}" stroke-width="1"/>')
    lines.append(f'<text x="{lx + 16}" y="120" fill="{TEXT}" font-family="{FONT_SANS}" font-size="12.5" font-weight="600">Safety Envelope Legend</text>')

    swatches = [
        ("#123B5D", 0.22, "MDNBR &gt; 3.00 · Deep Margin"),
        ("#123B5D", 0.12, "2.20 – 3.00 · Nominal Core"),
        ("#1F6E5C", 0.14, "1.60 – 2.20 · Safe Operating"),
        ("#B45309", 0.15, "1.30 – 1.60 · Caution Band"),
        ("#DC2626", 0.17, "1.00 – 1.30 · Limit Breach"),
        ("#B91C1C", 0.30, "MDNBR &lt; 1.00 · Film Boiling"),
    ]
    for idx, (col, op, lbl) in enumerate(swatches):
        yy = 138 + idx * 27
        lines.append(f'<rect x="{lx + 16}" y="{yy}" width="18" height="14" rx="2" fill="{PAPER}" stroke="{RULE}" stroke-width="0.8"/>')
        lines.append(f'<rect x="{lx + 16}" y="{yy}" width="18" height="14" rx="2" fill="{col}" opacity="{op:.2f}"/>')
        lines.append(f'<text x="{lx + 44}" y="{yy + 10.5}" fill="{TEXT}" font-family="{FONT_MONO}" font-size="9.8">{lbl}</text>')

    lines.append(f'<line x1="{lx + 16}" y1="312" x2="{lx + 232}" y2="312" stroke="{RULE}"/>')
    lines.append(f'<text x="{lx + 16}" y="333" fill="{MUTED}" font-family="{FONT_MONO}" font-size="9.6" font-weight="700">BOUNDARY CONTOURS</text>')
    contours = [
        (CRIMSON, "", "MDNBR = 1.30 (NRC/NNSA)"),
        (TERRACOTTA, "6,4", "MDNBR = 1.60 (Caution)"),
        (PRUSSIAN, "4,4", "MDNBR = 2.20 (Nominal)"),
        (VIOLET, "8,3", "T_cl = 2800 °C (UO2 Melt)"),
        (AXIS_INK, "3,2", "LOFA + Auto-SCRAM Path"),
    ]
    for idx, (col, dsh, lbl) in enumerate(contours):
        yy = 353 + idx * 23
        da = f' stroke-dasharray="{dsh}"' if dsh else ""
        lines.append(f'<line x1="{lx + 16}" y1="{yy}" x2="{lx + 44}" y2="{yy}" stroke="{col}" stroke-width="2.2"{da}/>')
        lines.append(f'<text x="{lx + 52}" y="{yy + 3.5}" fill="{TEXT}" font-family="{FONT_MONO}" font-size="9.6">{lbl}</text>')

    lines.append("</svg>")
    out = OUT_DIR / "05-operating-envelope-map.svg"
    out.write_text("\n".join(lines), encoding="utf-8")
    return out


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    files = [
        generate_fig1_axial_temperatures(),
        generate_fig2_radial_fuel_pin(),
        generate_fig3_chf_and_dnbr(),
        generate_fig4_lofa_transient(),
        generate_fig5_operating_envelope(),
    ]
    for p in files:
        print(f"[OK] Generated {p.relative_to(ROOT)} ({p.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
