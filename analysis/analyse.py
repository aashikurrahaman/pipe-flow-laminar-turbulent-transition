"""Reproduce the pipe-flow lab analysis from the raw readings.

Plain Python 3 (standard library only): no numpy or matplotlib needed.

    python analysis/analyse.py

Reads data/measurements.csv, prints the results table and the power-law fits,
writes data/results.csv and redraws the two figures in figures/ as SVG.
"""
import csv
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

# Rig and fluid constants (lab handout and our workbook, 09/10/2026, water at 17.5 degC)
L = 0.524          # distance between the pressure taps [m]
D = 0.003          # pipe inner diameter [m]
RHO_W = 999.0      # water density [kg/m3]
RHO_HG = 13600.0   # mercury density [kg/m3]
G = 9.81           # gravity [m/s2]
NU = 1.001e-6      # kinematic viscosity of water [m2/s]
S = math.pi * D ** 2 / 4

# Reading uncertainty we assumed (no instrument specs were available)
U_READ_MM = 1.0    # per meniscus reading [mm]
U_MASS_G = 1.0     # balance [g]
U_TIME_S = 1.0     # stopwatch reaction [s]


def analyse(row):
    m = float(row["mass_g"]) / 1000.0
    t = float(row["time_s"])
    a, b = float(row["reading_A_mm"]), float(row["reading_B_mm"])
    raw_dh_mm = abs(a - b)
    if row["manometer"] == "mercury/water":
        # Same pressure difference reads (rho_Hg - rho_w)/rho_w ~ 12.6x smaller on the mercury column
        dh_mm = raw_dh_mm * (RHO_HG - RHO_W) / RHO_W
    else:
        dh_mm = raw_dh_mm
    q = m / (RHO_W * t)
    u = q / S
    re = u * D / NU
    i = (dh_mm / 1000.0) / L
    psi = 2 * G * D * i / u ** 2
    # psi ~ dh / U^2 and U ~ m / t, so the relative uncertainties add in quadrature
    rel_dh = math.sqrt(2) * U_READ_MM / raw_dh_mm
    rel = math.sqrt(rel_dh ** 2 + (2 * U_MASS_G / (m * 1000)) ** 2 + (2 * U_TIME_S / t) ** 2)
    return {
        "point": int(row["point"]),
        "manometer": row["manometer"],
        "submitted": row["included_in_submitted_report"] == "yes",
        "Q_m3s": q, "U_ms": u, "Re": re, "dh_mm": dh_mm, "i": i, "psi": psi,
        "psi_poiseuille": 64 / re, "psi_blasius": 0.316 * re ** -0.25,
        "rel_uncertainty": rel,
    }


def fit_power_law(points):
    """Least squares on ln(psi) = ln(K) + n ln(Re). Returns K, n, R^2."""
    xs = [math.log(p["Re"]) for p in points]
    ys = [math.log(p["psi"]) for p in points]
    k = len(xs)
    mx, my = sum(xs) / k, sum(ys) / k
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    n = sxy / sxx
    c = my - n * mx
    ss_res = sum((y - (c + n * x)) ** 2 for x, y in zip(xs, ys))
    ss_tot = sum((y - my) ** 2 for y in ys)
    return math.exp(c), n, 1 - ss_res / ss_tot


# ----------------------------------------------------------------- tiny SVG log-log plotter
def loglog_svg(path, title, xlabel, ylabel, xlim, ylim, series, xticks, yticks, legend_left=False):
    w, h, ml, mr, mt, mb = 760, 500, 80, 30, 50, 70
    pw, ph = w - ml - mr, h - mt - mb

    def X(v):
        return ml + pw * (math.log10(v) - math.log10(xlim[0])) / (math.log10(xlim[1]) - math.log10(xlim[0]))

    def Y(v):
        return mt + ph * (1 - (math.log10(v) - math.log10(ylim[0])) / (math.log10(ylim[1]) - math.log10(ylim[0])))

    out = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" font-family="Segoe UI, Arial, sans-serif" font-size="13">',
           f'<defs><clipPath id="area"><rect x="{ml}" y="{mt}" width="{pw}" height="{ph}"/></clipPath></defs>',
           f'<rect width="{w}" height="{h}" fill="white"/>',
           f'<text x="{w/2}" y="28" text-anchor="middle" font-size="16" font-weight="600" fill="#222">{title}</text>']
    for v in xticks:
        out.append(f'<line x1="{X(v):.1f}" y1="{mt}" x2="{X(v):.1f}" y2="{mt+ph}" stroke="#e3e3e3"/>')
        out.append(f'<text x="{X(v):.1f}" y="{mt+ph+20}" text-anchor="middle" fill="#444">{v:g}</text>')
    for v in yticks:
        out.append(f'<line x1="{ml}" y1="{Y(v):.1f}" x2="{ml+pw}" y2="{Y(v):.1f}" stroke="#e3e3e3"/>')
        out.append(f'<text x="{ml-8}" y="{Y(v)+4:.1f}" text-anchor="end" fill="#444">{v:g}</text>')
    out.append(f'<rect x="{ml}" y="{mt}" width="{pw}" height="{ph}" fill="none" stroke="#888"/>')
    out.append(f'<text x="{ml+pw/2}" y="{h-20}" text-anchor="middle" fill="#222">{xlabel}</text>')
    out.append(f'<text transform="translate(22 {mt+ph/2}) rotate(-90)" text-anchor="middle" fill="#222">{ylabel}</text>')
    ly = mt + 18
    lx = ml + 215 if legend_left else ml + pw
    for s in series:
        pts = [(X(x), Y(y)) for x, y in zip(s["x"], s["y"])]
        if s["kind"] == "line":
            d = " ".join(f"{px:.1f},{py:.1f}" for px, py in pts)
            dash = ' stroke-dasharray="6 4"' if s.get("dashed") else ""
            out.append(f'<polyline points="{d}" fill="none" stroke="{s["color"]}" stroke-width="2"{dash} clip-path="url(#area)"/>')
            legend = f'<line x1="{lx-205}" y1="{ly-4}" x2="{lx-180}" y2="{ly-4}" stroke="{s["color"]}" stroke-width="2"{dash}/>'
        else:
            fill = "white" if s.get("hollow") else s["color"]
            for px, py in pts:
                out.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="5" fill="{fill}" stroke="{s["color"]}" stroke-width="2"/>')
            legend = f'<circle cx="{lx-192}" cy="{ly-4}" r="5" fill="{fill}" stroke="{s["color"]}" stroke-width="2"/>'
        out.append(legend)
        out.append(f'<text x="{lx-172}" y="{ly}" fill="#222">{s["label"]}</text>')
        ly += 20
    out.append("</svg>")
    path.write_text("\n".join(out), encoding="utf-8")


def main():
    with open(ROOT / "data" / "measurements.csv", newline="", encoding="utf-8") as f:
        rows = [analyse(r) for r in csv.DictReader(f)]

    print("pt  Re      U[m/s]  dh[mm]  psi_exp  psi_P    psi_B    dev_P%   +/-%")
    for r in rows:
        dev = 100 * (r["psi"] - r["psi_poiseuille"]) / r["psi_poiseuille"]
        flag = "" if r["submitted"] else "  (mercury point, re-analysed)"
        print(f'{r["point"]:<3} {r["Re"]:7.0f} {r["U_ms"]:7.3f} {r["dh_mm"]:7.1f} {r["psi"]:8.4f} '
              f'{r["psi_poiseuille"]:8.4f} {r["psi_blasius"]:8.4f} {dev:7.1f} {100*r["rel_uncertainty"]:6.1f}{flag}')

    lam = [r for r in rows if r["Re"] < 1100]
    upper = [r for r in rows if r["Re"] >= 1100 and r["submitted"]]
    for name, subset in (("laminar (points 1-6)", lam), ("upper branch (points 7-10)", upper)):
        k, n, r2 = fit_power_law(subset)
        print(f"fit {name}: psi = {k:.4g} * Re^{n:.3f}  (R2 = {r2:.3f})")
    mean_dev = sum(abs(r["psi"] - r["psi_poiseuille"]) / r["psi_poiseuille"] for r in lam) / len(lam)
    print(f"mean |deviation| from Poiseuille, points 1-6: {100*mean_dev:.1f} %")

    with open(ROOT / "data" / "results.csv", "w", newline="", encoding="utf-8") as f:
        cols = ["point", "manometer", "submitted", "Q_m3s", "U_ms", "Re", "dh_mm", "i", "psi",
                "psi_poiseuille", "psi_blasius", "rel_uncertainty"]
        wr = csv.DictWriter(f, fieldnames=cols)
        wr.writeheader()
        for r in rows:
            wr.writerow({c: (f"{r[c]:.6g}" if isinstance(r[c], float) else r[c]) for c in cols})

    re_line = [100 * 1.1 ** k for k in range(0, 46)]
    sub = [r for r in rows if r["submitted"]]
    hg = [r for r in rows if not r["submitted"]]
    loglog_svg(
        ROOT / "figures" / "psi_vs_reynolds.svg",
        "Friction coefficient against Reynolds number (log-log)",
        "Reynolds number Re_D", "Linear head-loss coefficient ψ",
        (100, 5000), (0.01, 0.6),
        [
            {"kind": "line", "x": re_line, "y": [64 / x for x in re_line], "color": "#d9772b", "label": "Poiseuille 64/Re"},
            {"kind": "line", "x": re_line, "y": [0.316 * x ** -0.25 for x in re_line], "color": "#7a7a7a", "label": "Blasius 0.316 Re^-1/4", "dashed": True},
            {"kind": "points", "x": [r["Re"] for r in sub], "y": [r["psi"] for r in sub], "color": "#1f6fb2", "label": "Measured (water/air)"},
            {"kind": "points", "x": [r["Re"] for r in hg], "y": [r["psi"] for r in hg], "color": "#1f6fb2", "label": "Mercury point, corrected", "hollow": True},
        ],
        [100, 200, 500, 1000, 2000, 5000], [0.01, 0.02, 0.05, 0.1, 0.2, 0.5],
    )
    u_line = [0.04 * 1.1 ** k for k in range(0, 40)]
    i0 = rows[3]["i"] / rows[3]["U_ms"]  # anchor the slope-1 guide on point 4
    loglog_svg(
        ROOT / "figures" / "head_loss_vs_velocity.svg",
        "Linear head loss against mean velocity (log-log)",
        "Mean velocity U [m/s]", "Linear head loss i = Δh / L [-]",
        (0.04, 1.5), (0.01, 2),
        [
            {"kind": "line", "x": u_line, "y": [i0 * x for x in u_line], "color": "#d9772b", "label": "slope 1 (laminar)"},
            {"kind": "line", "x": u_line, "y": [rows[9]["i"] * (x / rows[9]["U_ms"]) ** 1.75 for x in u_line], "color": "#7a7a7a", "label": "slope 7/4 (Blasius)", "dashed": True},
            {"kind": "points", "x": [r["U_ms"] for r in sub], "y": [r["i"] for r in sub], "color": "#1f6fb2", "label": "Measured (water/air)"},
            {"kind": "points", "x": [r["U_ms"] for r in hg], "y": [r["i"] for r in hg], "color": "#1f6fb2", "label": "Mercury point, corrected", "hollow": True},
        ],
        [0.05, 0.1, 0.2, 0.5, 1], [0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1, 2],
        legend_left=True,
    )
    print("wrote data/results.csv, figures/psi_vs_reynolds.svg, figures/head_loss_vs_velocity.svg")


if __name__ == "__main__":
    main()
