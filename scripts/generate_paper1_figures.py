#!/usr/bin/env python3
"""
Generate publication-grade native vector PDF figures for Paper I
(zero external dependencies; pure PDF 1.4 vector primitives + Helvetica fonts):
  1. paper/fig1_clash_weak_lensing.pdf
     (a) 13-bin Umetsu+2016 CLASH stacked surface mass density Sigma(R) vs models
     (b) Projected outskirt ratio Sigma(R) / Sigma_NFW,1h(R) showing 2.5-3.6x Euclid/DESI excess
  2. paper/fig2_boltzmann_constraints.pdf
     (a) Single-operator (K_2, xi_cov) plane showing 10^6x empty intersection
     (b) Full relativistic Planck 2018 Delta chi^2(L_grad): Fixed vs 6-param Marginalized + S_8
"""

import csv
import json
import math
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import repro_tables as rt


class VectorPDF:
    """Clean, minimal native PDF 1.4 vector canvas with Helvetica & Helvetica-Bold."""

    def __init__(self, width: float, height: float):
        self.w = width
        self.h = height
        self.cmds: list[str] = []

    def raw(self, s: str):
        self.cmds.append(s)

    def rgb_stroke(self, r: float, g: float, b: float):
        self.cmds.append(f"{r:.3f} {g:.3f} {b:.3f} RG")

    def rgb_fill(self, r: float, g: float, b: float):
        self.cmds.append(f"{r:.3f} {g:.3f} {b:.3f} rg")

    def lw(self, w: float):
        self.cmds.append(f"{w:.2f} w")

    def dash(self, arr: list[float] | None = None):
        if not arr:
            self.cmds.append("[] 0 d")
        else:
            s = " ".join(f"{x:.1f}" for x in arr)
            self.cmds.append(f"[{s}] 0 d")

    def rect(self, x: float, y: float, w: float, h: float, stroke=True, fill=False):
        op = "B" if (stroke and fill) else ("f" if fill else "S")
        self.cmds.append(f"{x:.2f} {y:.2f} {w:.2f} {h:.2f} re {op}")

    def line(self, x1: float, y1: float, x2: float, y2: float):
        self.cmds.append(f"{x1:.2f} {y1:.2f} m {x2:.2f} {y2:.2f} l S")

    def polyline(self, pts: list[tuple[float, float]]):
        if len(pts) < 2:
            return
        s = [f"{pts[0][0]:.2f} {pts[0][1]:.2f} m"]
        for x, y in pts[1:]:
            s.append(f"{x:.2f} {y:.2f} l")
        s.append("S")
        self.cmds.append(" ".join(s))

    def polygon(self, pts: list[tuple[float, float]], stroke=False, fill=True):
        if len(pts) < 3:
            return
        s = [f"{pts[0][0]:.2f} {pts[0][1]:.2f} m"]
        for x, y in pts[1:]:
            s.append(f"{x:.2f} {y:.2f} l")
        op = "b" if (stroke and fill) else ("f" if fill else "s")
        s.append(op)
        self.cmds.append(" ".join(s))

    def circle(self, cx: float, cy: float, r: float, stroke=True, fill=True):
        k = 0.55228475 * r
        op = "B" if (stroke and fill) else ("f" if fill else "S")
        self.cmds.append(
            f"{cx+r:.2f} {cy:.2f} m "
            f"{cx+r:.2f} {cy+k:.2f} {cx+k:.2f} {cy+r:.2f} {cx:.2f} {cy+r:.2f} c "
            f"{cx-k:.2f} {cy+r:.2f} {cx-r:.2f} {cy+k:.2f} {cx-r:.2f} {cy:.2f} c "
            f"{cx-r:.2f} {cy-k:.2f} {cx-k:.2f} {cy-r:.2f} {cx:.2f} {cy-r:.2f} c "
            f"{cx+k:.2f} {cy-r:.2f} {cx+r:.2f} {cy-k:.2f} {cx+r:.2f} {cy:.2f} c {op}"
        )

    def clip_rect(self, x: float, y: float, w: float, h: float):
        self.cmds.append(f"q {x:.2f} {y:.2f} {w:.2f} {h:.2f} re W n")

    def unclip(self):
        self.cmds.append("Q")

    def text(self, x: float, y: float, s: str, size: float = 8.0, bold: bool = False, align: str = "left", rotate: float = 0.0):
        # Estimate Helvetica text width for clean centering/right-align (~0.52 * size * len)
        esc = s.replace("\\", "\\\\").replace("(", "\\(").replace(")", "\\)")
        w_est = sum(0.28 if c in " .,:;iIl1|!()" else (0.72 if c in "MWmw" else 0.54) for c in s) * size
        font = "/F2" if bold else "/F1"
        if rotate == 0.0:
            tx = x - (0.5 * w_est if align == "center" else (w_est if align == "right" else 0.0))
            self.cmds.append(f"BT {font} {size:.1f} Tf 1 0 0 1 {tx:.2f} {y:.2f} Tm ({esc}) Tj ET")
        else:
            rad = math.radians(rotate)
            ca, sa = math.cos(rad), math.sin(rad)
            dx = -(0.5 * w_est if align == "center" else (w_est if align == "right" else 0.0))
            tx = x + dx * ca
            ty = y + dx * sa
            self.cmds.append(f"BT {font} {size:.1f} Tf {ca:.4f} {sa:.4f} {-sa:.4f} {ca:.4f} {tx:.2f} {ty:.2f} Tm ({esc}) Tj ET")

    def save(self, path: Path):
        stream = ("\n".join(self.cmds) + "\n").encode("latin-1")
        objs = [
            b"1 0 obj\n<< /Type /Catalog /Pages 2 0 R >>\nendobj\n",
            b"2 0 obj\n<< /Type /Pages /Kids [3 0 R] /Count 1 >>\nendobj\n",
            f"3 0 obj\n<< /Type /Page /Parent 2 0 R /MediaBox [0 0 {self.w:.1f} {self.h:.1f}] "
            f"/Resources << /Font << /F1 5 0 R /F2 6 0 R >> >> /Contents 4 0 R >>\nendobj\n".encode("ascii"),
            b"4 0 obj\n<< /Length " + str(len(stream)).encode("ascii") + b" >>\nstream\n" + stream + b"endstream\nendobj\n",
            b"5 0 obj\n<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica /Encoding /WinAnsiEncoding >>\nendobj\n",
            b"6 0 obj\n<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica-Bold /Encoding /WinAnsiEncoding >>\nendobj\n",
        ]
        out = bytearray(b"%PDF-1.4\n")
        offs = []
        for o in objs:
            offs.append(len(out))
            out += o
        xref = len(out)
        out += f"xref\n0 {len(objs)+1}\n0000000000 65535 f \n".encode("ascii")
        for off in offs:
            out += f"{off:010d} 00000 n \n".encode("ascii")
        out += f"trailer\n<< /Size {len(objs)+1} /Root 1 0 R >>\nstartxref\n{xref}\n%%EOF\n".encode("ascii")
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(out)


def build_fig1_clash(out_path: Path):
    # Load CLASH 13 bins and compute dense smooth curves!
    bins = []
    with (rt.DATA_DIR / "clash_umetsu2016_stacked_13.csv").open("r", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            bins.append({
                "R": float(row["R_Mpc_h07"]),
                "obs": float(row["Sigma_hMsun_Mpc2"]),
                "err": float(row["Sigma_err_hMsun_Mpc2"]),
            })

    r_grid = [math.exp(math.log(0.002) + (math.log(30.0) - math.log(0.002)) * i / 699) for i in range(700)]
    M_bar_raw = rt.build_clash_baryons(r_grid, "cosmic_cap")
    M_bar_spl = rt.build_clash_baryons(r_grid, "steep_splash")
    R_plot = [math.exp(math.log(0.032) + (math.log(5.5) - math.log(0.032)) * i / 65) for i in range(66)]

    rho_nfw = [rt.clash_nfw_rho(r) for r in r_grid]
    rho_nfw_tr = [rt.clash_nfw_rho(r) / ((1.0 + (r / (3.0 * rt.R200C_MPC)) ** 2) ** 2) for r in r_grid]
    sig_nfw_1h = [rt.abel_project(R, r_grid, rho_nfw) / rt.H_CLASH for R in R_plot]
    sig_nfw_2h = [rt.abel_project(R, r_grid, rho_nfw_tr) / rt.H_CLASH + rt.approx_2halo_sigma(R, 9.3) / rt.H_CLASH for R in R_plot]
    obs_nfw_1h = [rt.abel_project(b["R"], r_grid, rho_nfw) / rt.H_CLASH for b in bins]

    def curve(mb, x0, p_exp, rcm):
        _, re_arr, _ = rt.solve_clash_model(r_grid, mb, x0, p_exp, rcm, False, False)
        return [rt.abel_project(R, r_grid, re_arr) / rt.H_CLASH for R in R_plot]

    c_mond = curve(M_bar_raw, None, None, None)
    c_untr = curve(M_bar_raw, 2.58e-5, 1.777, None)
    c_p18 = curve(M_bar_raw, 1.99e-5, 1.80, 2.0)
    c_p20 = curve(M_bar_raw, 2.289e-5, 2.00, 2.0)
    c_spl = curve(M_bar_spl, 1.99e-5, 1.80, 2.0)

    W, H = 520.0, 225.0
    pdf = VectorPDF(W, H)
    pdf.rgb_fill(1, 1, 1)
    pdf.rect(0, 0, W, H, stroke=False, fill=True)

    # Panel A: log10 R in [-1.52, 0.76], log10 Sigma in [13.0, 15.75]
    axA, ayA, awA, ahA = 44.0, 34.0, 212.0, 168.0
    lx0, lx1 = -1.52, 0.76
    ly0, ly1 = 13.0, 15.75

    def xA(R): return axA + (math.log10(R) - lx0) / (lx1 - lx0) * awA
    def yA(S): return ayA + (math.log10(max(S, 1e12)) - ly0) / (ly1 - ly0) * ahA

    pdf.rgb_fill(0.985, 0.988, 0.992)
    pdf.rect(axA, ayA, awA, ahA, stroke=False, fill=True)

    # Grid & Ticks A
    pdf.lw(0.4); pdf.rgb_stroke(0.86, 0.88, 0.90); pdf.dash([2, 2])
    for R_tk, lbl in [(0.05, "0.05"), (0.1, "0.1"), (0.5, "0.5"), (1.0, "1"), (2.0, "2"), (5.0, "5")]:
        px = xA(R_tk)
        pdf.line(px, ayA, px, ayA + ahA)
        pdf.rgb_fill(0.2, 0.2, 0.2); pdf.text(px, ayA - 10, lbl, 7.0, align="center")
    for ly, lbl in [(13.0, "10^13"), (14.0, "10^14"), (15.0, "10^15")]:
        py = ayA + (ly - ly0) / (ly1 - ly0) * ahA
        pdf.line(axA, py, axA + awA, py)
        pdf.rgb_fill(0.2, 0.2, 0.2); pdf.text(axA - 4, py - 2.5, lbl, 7.0, align="right")

    # Reference vertical lines R_500, R_200, r_ta
    pdf.clip_rect(axA, ayA, awA, ahA)
    pdf.lw(0.6); pdf.rgb_stroke(0.65, 0.68, 0.72); pdf.dash([3, 2])
    for r_ref, r_lbl, dx, dy, al in [
        (rt.R500C_MPC, "R500", -2, -10, "right"),
        (rt.R200C_MPC, "R200", 2, -10, "left"),
        (2 * rt.R200C_MPC, "r_ta", -2, -21, "right"),
    ]:
        px = xA(r_ref)
        pdf.line(px, ayA, px, ayA + ahA)
        pdf.rgb_fill(0.42, 0.45, 0.50); pdf.text(px + dx, ayA + ahA + dy, r_lbl, 6.2, align=al)

    # Curves A
    def plotA(ys, col, w, dash=None):
        pdf.rgb_stroke(*col); pdf.lw(w); pdf.dash(dash)
        pdf.polyline([(xA(R), yA(S)) for R, S in zip(R_plot, ys)])

    plotA(sig_nfw_2h, (0.45, 0.48, 0.52), 1.1, [4, 2])
    plotA(c_mond, (0.82, 0.18, 0.18), 1.0, [1.5, 2.0])
    plotA(c_untr, (0.88, 0.48, 0.08), 1.0, [4, 2, 1, 2])
    plotA(c_spl, (0.05, 0.60, 0.50), 0.9, [2.5, 1.5])
    plotA(c_p20, (0.02, 0.48, 0.65), 1.2, [4, 2])
    plotA(c_p18, (0.06, 0.24, 0.62), 1.5, None)

    # Data points with error bars A
    pdf.dash(None); pdf.lw(0.8); pdf.rgb_stroke(0.08, 0.08, 0.10); pdf.rgb_fill(0.08, 0.08, 0.10)
    for b in bins:
        px, py = xA(b["R"]), yA(b["obs"])
        ylo = yA(max(b["obs"] - b["err"], 1e12))
        yhi = yA(b["obs"] + b["err"])
        pdf.line(px, ylo, px, yhi)
        pdf.circle(px, py, 2.0, stroke=False, fill=True)
    pdf.unclip()

    # Legend inside Panel A (bottom-left)
    lx_box, ly_box = axA + 6, ayA + 6
    pdf.rgb_fill(1, 1, 1); pdf.rgb_stroke(0.8, 0.82, 0.85); pdf.lw(0.5); pdf.dash(None)
    pdf.rect(lx_box, ly_box, 108, 70, stroke=True, fill=True)
    leg_items = [
        ("Turnaround p=1.80 (raw)", (0.06, 0.24, 0.62), 1.5, None),
        ("Canonical p=2.00 (raw)", (0.02, 0.48, 0.65), 1.2, [4, 2]),
        ("Splashback gas sens.", (0.05, 0.60, 0.50), 0.9, [2.5, 1.5]),
        ("LCDM NFW+2h (2-param)", (0.45, 0.48, 0.52), 1.1, [4, 2]),
        ("Untruncated (killed)", (0.88, 0.48, 0.08), 1.0, [4, 2, 1, 2]),
        ("Fixed-a0 MOND (killed)", (0.82, 0.18, 0.18), 1.0, [1.5, 2.0]),
    ]
    for idx, (lbl, col, w, dsh) in enumerate(leg_items):
        yy = ly_box + 62 - idx * 10.5
        pdf.rgb_stroke(*col); pdf.lw(w); pdf.dash(dsh)
        pdf.line(lx_box + 4, yy + 2, lx_box + 18, yy + 2)
        pdf.rgb_fill(0.12, 0.12, 0.15); pdf.text(lx_box + 21, yy, lbl, 6.2)

    pdf.dash(None); pdf.lw(0.9); pdf.rgb_stroke(0.1, 0.1, 0.12)
    pdf.rect(axA, ayA, awA, ahA, stroke=True, fill=False)
    pdf.rgb_fill(0.1, 0.1, 0.12)
    pdf.text(axA + awA / 2, ayA + ahA + 6, "(a) CLASH 16-Cluster Stacked Surface Mass Density", 8.0, bold=True, align="center")
    pdf.text(axA + awA / 2, ayA - 22, "Projected Radius R (Mpc)", 7.5, bold=True, align="center")
    pdf.text(12, ayA + ahA / 2, "Sigma(R)  [h M_sun / Mpc^2]", 7.5, bold=True, align="center", rotate=90)

    # =========================================================================
    # Panel B: Ratio Sigma(R) / Sigma_NFW,1h(R) on R in [0.1, 5.5] Mpc
    # =========================================================================
    axB, ayB, awB, ahB = 296.0, 34.0, 212.0, 168.0
    bx0, bx1 = -1.05, 0.76
    by0, by1 = 0.2, 4.4

    def xB(R): return axB + (math.log10(R) - bx0) / (bx1 - bx0) * awB
    def yB(rat): return ayB + (rat - by0) / (by1 - by0) * ahB

    pdf.rgb_fill(0.985, 0.988, 0.992)
    pdf.rect(axB, ayB, awB, ahB, stroke=False, fill=True)

    # Shaded Euclid/DESI target zone (R > 3.0 Mpc)
    pdf.clip_rect(axB, ayB, awB, ahB)
    pdf.rgb_fill(0.90, 0.96, 0.99)
    pdf.rect(xB(3.0), ayB, xB(5.8) - xB(3.0), ahB, stroke=False, fill=True)
    pdf.rgb_fill(1, 1, 1); pdf.rgb_stroke(0.65, 0.80, 0.90); pdf.lw(0.5); pdf.dash(None)
    pdf.rect(axB + 8, ayB + ahB - 28, 76, 22, stroke=True, fill=True)
    pdf.rgb_fill(0.05, 0.35, 0.55)
    pdf.text(axB + 46, ayB + ahB - 15, "Shaded: Euclid/DESI", 6.2, bold=True, align="center")
    pdf.text(axB + 46, ayB + ahB - 23, "2.5-3.6x Outskirt Zone", 5.9, align="center")

    # Grid & Ticks B
    pdf.lw(0.4); pdf.rgb_stroke(0.84, 0.86, 0.89); pdf.dash([2, 2])
    for R_tk in (0.1, 0.3, 1.0, 2.0, 3.0, 5.0):
        px = xB(R_tk)
        pdf.line(px, ayB, px, ayB + ahB)
    for ry in (1.0, 2.0, 3.0, 4.0):
        py = yB(ry)
        pdf.line(axB, py, axB + awB, py)
    # Unity line
    pdf.lw(0.7); pdf.rgb_stroke(0.5, 0.52, 0.55); pdf.dash([3, 2])
    pdf.line(axB, yB(1.0), axB + awB, yB(1.0))

    # Ratio curves B
    def plotB(ys, col, w, dash=None):
        pdf.rgb_stroke(*col); pdf.lw(w); pdf.dash(dash)
        pts = [(xB(R), yB(S / S0)) for R, S, S0 in zip(R_plot, ys, sig_nfw_1h) if R >= 0.09]
        pdf.polyline(pts)

    plotB(sig_nfw_2h, (0.45, 0.48, 0.52), 1.2, [4, 2])
    plotB(c_untr, (0.88, 0.48, 0.08), 1.0, [4, 2, 1, 2])
    plotB(c_spl, (0.05, 0.60, 0.50), 1.0, [2.5, 1.5])
    plotB(c_p20, (0.02, 0.48, 0.65), 1.2, [4, 2])
    plotB(c_p18, (0.06, 0.24, 0.62), 1.5, None)

    # Observed data points B (R >= 0.1 Mpc)
    pdf.dash(None); pdf.lw(0.8); pdf.rgb_stroke(0.08, 0.08, 0.10); pdf.rgb_fill(0.08, 0.08, 0.10)
    for b, s0 in zip(bins, obs_nfw_1h):
        if b["R"] < 0.095:
            continue
        px = xB(b["R"])
        rat = b["obs"] / s0
        er = b["err"] / s0
        pdf.line(px, yB(max(by0, rat - er)), px, yB(min(by1, rat + er)))
        pdf.circle(px, yB(rat), 2.0, stroke=False, fill=True)
    pdf.unclip()

    for R_tk, lbl in [(0.1, "0.1"), (0.3, "0.3"), (1.0, "1"), (2.0, "2"), (3.0, "3"), (5.0, "5")]:
        pdf.rgb_fill(0.2, 0.2, 0.2); pdf.text(xB(R_tk), ayB - 10, lbl, 7.0, align="center")
    for ry, lbl in [(1.0, "1.0"), (2.0, "2.0"), (3.0, "3.0"), (4.0, "4.0")]:
        pdf.rgb_fill(0.2, 0.2, 0.2); pdf.text(axB - 4, yB(ry) - 2.5, lbl, 7.0, align="right")

    pdf.dash(None); pdf.lw(0.9); pdf.rgb_stroke(0.1, 0.1, 0.12)
    pdf.rect(axB, ayB, awB, ahB, stroke=True, fill=False)
    pdf.rgb_fill(0.1, 0.1, 0.12)
    pdf.text(axB + awB / 2, ayB + ahB + 6, "(b) Projected Outskirt Excess vs. 1-Halo NFW", 8.0, bold=True, align="center")
    pdf.text(axB + awB / 2, ayB - 22, "Projected Radius R (Mpc)", 7.5, bold=True, align="center")
    pdf.text(269, ayB + ahB / 2, "Sigma(R) / Sigma_NFW,1h(R)", 7.5, bold=True, align="center", rotate=90)

    pdf.save(out_path)
    print(f"Generated {out_path} ({out_path.stat().st_size} bytes)")


def build_fig2_boltzmann(out_path: Path):
    d35 = json.loads((ROOT / "results" / "35_marginalized_6param_planck_bound.json").read_text())
    W, H = 520.0, 225.0
    pdf = VectorPDF(W, H)
    pdf.rgb_fill(1, 1, 1)
    pdf.rect(0, 0, W, H, stroke=False, fill=True)

    # =========================================================================
    # Panel A: Single-Operator (log10 K_2, log10 xi_cov [pc]) Empty Intersection
    # =========================================================================
    axA, ayA, awA, ahA = 44.0, 34.0, 206.0, 168.0
    k2_min, k2_max = -8.0, 0.0
    xi_min, xi_max = -5.0, 7.0

    def xA(lk2): return axA + (lk2 - k2_min) / (k2_max - k2_min) * awA
    def yA(lxi): return ayA + (lxi - xi_min) / (xi_max - xi_min) * ahA

    pdf.rgb_fill(0.985, 0.988, 0.992)
    pdf.rect(axA, ayA, awA, ahA, stroke=False, fill=True)

    pdf.lw(0.4); pdf.rgb_stroke(0.86, 0.88, 0.90); pdf.dash([2, 2])
    for lk2 in (-8, -6, -4, -2, 0):
        px = xA(lk2); pdf.line(px, ayA, px, ayA + ahA)
        pdf.rgb_fill(0.2, 0.2, 0.2); pdf.text(px, ayA - 10, f"10^{lk2}", 6.8, align="center")
    for lxi in (-4, -2, 0, 2, 4, 6):
        py = yA(lxi); pdf.line(axA, py, axA + awA, py)
        lbl = "1" if lxi == 0 else f"10^{lxi}"
        pdf.rgb_fill(0.2, 0.2, 0.2); pdf.text(axA - 4, py - 2.5, lbl, 6.8, align="right")

    pdf.clip_rect(axA, ayA, awA, ahA)
    # Planck allowed region L <= 0.35 pc (teal tint)
    pdf.rgb_fill(0.84, 0.95, 0.94)
    pdf.polygon([
        (xA(k2_min), yA(0.5 * k2_min + math.log10(0.35))),
        (xA(k2_max), yA(0.5 * k2_max + math.log10(0.35))),
        (xA(k2_max), yA(xi_min - 2)),
        (xA(k2_min), yA(xi_min - 2)),
    ])
    # Static cluster band R_dec in [450, 650] kpc (amber)
    pdf.rgb_fill(0.98, 0.78, 0.35); pdf.rgb_stroke(0.75, 0.40, 0.05); pdf.lw(0.9); pdf.dash(None)
    pdf.polygon([
        (xA(k2_min), yA(0.5 * k2_min + math.log10(4.5e5))),
        (xA(k2_max), yA(0.5 * k2_max + math.log10(4.5e5))),
        (xA(k2_max), yA(0.5 * k2_max + math.log10(6.5e5))),
        (xA(k2_min), yA(0.5 * k2_min + math.log10(6.5e5))),
    ], stroke=True, fill=True)

    # Boundary lines: L = 0.35 pc, 1.20 pc (marg), 3.34 pc
    for L_val, col, dsh, w in [
        (0.35, (0.04, 0.48, 0.44), None, 1.4),
        (1.20, (0.06, 0.35, 0.65), [4, 2], 1.1),
        (3.34, (0.78, 0.16, 0.16), [2, 2], 1.0),
    ]:
        pdf.rgb_stroke(*col); pdf.lw(w); pdf.dash(dsh)
        pdf.line(xA(k2_min), yA(0.5 * k2_min + math.log10(L_val)), xA(k2_max), yA(0.5 * k2_max + math.log10(L_val)))

    # 10^6x Empty Intersection arrow at log10 K_2 = -4
    gx = xA(-4.0)
    gy_top = yA(0.5 * (-4.0) + math.log10(4.5e5)) - 2
    gy_bot = yA(0.5 * (-4.0) + math.log10(1.20)) + 2
    pdf.rgb_stroke(0.68, 0.10, 0.10); pdf.lw(1.2); pdf.dash(None)
    pdf.line(gx, gy_bot, gx, gy_top)
    pdf.rgb_fill(1, 1, 1); pdf.lw(0.6)
    pdf.rect(gx - 54, 0.5 * (gy_top + gy_bot) - 11, 108, 22, stroke=True, fill=True)
    pdf.rgb_fill(0.68, 0.10, 0.10)
    pdf.text(gx - 2, 0.5 * (gy_top + gy_bot) + 2, "EMPTY INTERSECTION", 6.4, bold=True, align="center")
    pdf.text(gx - 2, 0.5 * (gy_top + gy_bot) - 7, "10^6x gap -> decouple x0", 5.9, align="center")

    pdf.rgb_fill(0.58, 0.30, 0.04); pdf.text(xA(-7.2), yA(4.5), "Static Clusters: R_dec = 450-650 kpc", 6.4, bold=True)
    pdf.rgb_fill(0.04, 0.44, 0.40); pdf.text(xA(-5.5), yA(-4.1), "Planck Allowed (L <= 0.35 pc)", 6.4, bold=True)
    pdf.unclip()

    pdf.dash(None); pdf.lw(0.9); pdf.rgb_stroke(0.1, 0.1, 0.12)
    pdf.rect(axA, ayA, awA, ahA, stroke=True, fill=False)
    pdf.rgb_fill(0.1, 0.1, 0.12)
    pdf.text(axA + awA / 2, ayA + ahA + 6, "(a) Single-Operator (K2, xi_cov) No-Go Plane", 8.0, bold=True, align="center")
    pdf.text(axA + awA / 2, ayA - 22, "Constant Stiffness K2", 7.5, bold=True, align="center")
    pdf.text(12, ayA + ahA / 2, "Covariant Gradient Scale xi_cov (pc)", 7.5, bold=True, align="center", rotate=90)

    # =========================================================================
    # Panel B: Planck 2018 Delta chi^2(L_grad): Fixed vs 6-Param Marginalized
    # =========================================================================
    axB, ayB, awB, ahB = 294.0, 34.0, 198.0, 168.0
    L_min, L_max = 0.0, 1.25
    dc_min, dc_max = -5.5, 21.0

    def xB(L): return axB + (L - L_min) / (L_max - L_min) * awB
    def yB(dc): return ayB + (dc - dc_min) / (dc_max - dc_min) * ahB

    pdf.rgb_fill(0.985, 0.988, 0.992)
    pdf.rect(axB, ayB, awB, ahB, stroke=False, fill=True)

    pdf.clip_rect(axB, ayB, awB, ahB)
    # Shaded conservative fixed zone (0..0.35 pc) & marginalized favored zone (0.35..1.20 pc)
    pdf.rgb_fill(0.86, 0.96, 0.91)
    pdf.rect(xB(0.0), ayB, xB(0.35) - xB(0.0), ahB, stroke=False, fill=True)
    pdf.rgb_fill(0.92, 0.95, 0.99)
    pdf.rect(xB(0.35), ayB, xB(1.20) - xB(0.35), ahB, stroke=False, fill=True)

    # Grid & reference lines B
    pdf.lw(0.4); pdf.rgb_stroke(0.84, 0.86, 0.89); pdf.dash([2, 2])
    for L_tk in (0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2):
        pdf.line(xB(L_tk), ayB, xB(L_tk), ayB + ahB)
    for dc_tk in (-4, 0, 4, 9, 15, 20):
        pdf.line(axB, yB(dc_tk), axB + awB, yB(dc_tk))

    # Zero line and 2-sigma (dChi2 = 4) line
    pdf.lw(0.7); pdf.rgb_stroke(0.4, 0.42, 0.45); pdf.dash(None)
    pdf.line(axB, yB(0.0), axB + awB, yB(0.0))
    pdf.rgb_stroke(0.75, 0.20, 0.20); pdf.dash([3, 2])
    pdf.line(axB, yB(4.0), axB + awB, yB(4.0))
    pdf.rgb_fill(0.72, 0.15, 0.15); pdf.text(axB + 4, yB(4.0) + 3, "2-sigma (dChi2 = +4)", 6.0)

    # Extract Exp 35 curves (up to 1.20 pc)
    order = ["LCDM_0", "L_0p20pc", "L_0p35pc", "L_0p50pc", "L_0p65pc", "L_0p80pc", "L_1p00pc", "L_1p20pc"]
    Ls = [d35["models"][k]["L_grad_pc"] for k in order]
    dc_fix = [d35["models"][k]["dChi2_fixed"] for k in order]
    dc_marg = [d35["models"][k]["dChi2_marg_6param_tauPrior"] for k in order]
    s8s = [d35["models"][k]["S8_fixed_cosmo"] for k in order]

    # Plot Fixed dChi2 (red-orange solid)
    pdf.rgb_stroke(0.80, 0.18, 0.15); pdf.lw(1.5); pdf.dash(None)
    pdf.polyline([(xB(L), yB(dc)) for L, dc in zip(Ls, dc_fix)])
    pdf.rgb_fill(0.80, 0.18, 0.15)
    for L, dc in zip(Ls, dc_fix):
        pdf.circle(xB(L), yB(dc), 2.1, stroke=False, fill=True)

    # Plot 6-Param Marginalized dChi2 (deep blue solid)
    pdf.rgb_stroke(0.06, 0.26, 0.65); pdf.lw(1.6); pdf.dash(None)
    pdf.polyline([(xB(L), yB(dc)) for L, dc in zip(Ls, dc_marg)])
    pdf.rgb_fill(0.06, 0.26, 0.65)
    for L, dc in zip(Ls, dc_marg):
        pdf.circle(xB(L), yB(dc), 2.2, stroke=False, fill=True)

    # Plot exact nonlinear CAMB check at L = 0.80 pc (-2.985) as open diamond/circle
    pdf.rgb_stroke(0.02, 0.55, 0.45); pdf.rgb_fill(1, 1, 1); pdf.lw(1.1)
    pdf.circle(xB(0.80), yB(-2.985), 3.3, stroke=True, fill=True)

    # Plot S_8 on right axis (mapped linearly: S_8 in [0.79, 0.84] -> dc in [-5.5, 21.0])
    def yS8(s8): return ayB + (s8 - 0.79) / (0.84 - 0.79) * ahB
    pdf.rgb_stroke(0.05, 0.52, 0.35); pdf.lw(1.2); pdf.dash([4, 2])
    pdf.polyline([(xB(L), yS8(s)) for L, s in zip(Ls, s8s)])

    # Compact legend top-left of Panel B
    pdf.rgb_fill(1, 1, 1); pdf.rgb_stroke(0.8, 0.82, 0.85); pdf.lw(0.5); pdf.dash(None)
    pdf.rect(axB + 5, ayB + ahB - 48, 108, 43, stroke=True, fill=True)
    for idx, (lbl, col, dsh) in enumerate([
        ("Fixed cosmology dChi2", (0.80, 0.18, 0.15), None),
        ("6-param marg. (+tau)", (0.06, 0.26, 0.65), None),
        ("Linear S8 (right axis)", (0.05, 0.52, 0.35), [4, 2]),
    ]):
        yy = ayB + ahB - 14 - idx * 12
        pdf.rgb_stroke(*col); pdf.lw(1.3); pdf.dash(dsh)
        pdf.line(axB + 9, yy + 2, axB + 22, yy + 2)
        pdf.rgb_fill(0.12, 0.12, 0.15); pdf.text(axB + 25, yy, lbl, 6.2)

    pdf.rgb_fill(0.04, 0.42, 0.28); pdf.text(xB(0.175), ayB + 7, "Fixed OK", 6.0, bold=True, align="center")
    pdf.rgb_fill(0.06, 0.26, 0.65); pdf.text(xB(0.75), yB(-4.8), "6p Marg. Favored (open: NL check)", 5.8, bold=True, align="center")
    pdf.unclip()

    # Ticks B (left, bottom, right)
    for L_tk in (0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2):
        pdf.rgb_fill(0.2, 0.2, 0.2); pdf.text(xB(L_tk), ayB - 10, f"{L_tk:.1f}", 6.8, align="center")
    for dc_tk in (-4, 0, 4, 9, 15, 20):
        pdf.rgb_fill(0.2, 0.2, 0.2); pdf.text(axB - 4, yB(dc_tk) - 2.5, f"{dc_tk:+d}" if dc_tk != 0 else "0", 6.8, align="right")
    for s8_tk in (0.80, 0.81, 0.82, 0.83):
        pdf.rgb_fill(0.05, 0.48, 0.32); pdf.text(axB + awB + 3, yS8(s8_tk) - 2.5, f"{s8_tk:.2f}", 6.5, align="left")

    pdf.dash(None); pdf.lw(0.9); pdf.rgb_stroke(0.1, 0.1, 0.12)
    pdf.rect(axB, ayB, awB, ahB, stroke=True, fill=False)
    pdf.rgb_fill(0.1, 0.1, 0.12)
    pdf.text(axB + awB / 2, ayB + ahB + 6, "(b) Planck 2018 (215 Bins): Fixed vs. 6p Marginalized", 8.0, bold=True, align="center")
    pdf.text(axB + awB / 2, ayB - 22, "Gradient Scale L_grad = xi_cov / sqrt(K2) (pc)", 7.5, bold=True, align="center")
    pdf.text(266, ayB + ahB / 2, "Delta chi^2 (215 Planck Bins)", 7.5, bold=True, align="center", rotate=90)
    pdf.rgb_fill(0.05, 0.48, 0.32)
    pdf.text(513, ayB + ahB / 2, "Linear S8", 7.2, bold=True, align="center", rotate=90)

    pdf.save(out_path)
    print(f"Generated {out_path} ({out_path.stat().st_size} bytes)")


if __name__ == "__main__":
    build_fig1_clash(ROOT / "paper" / "fig1_clash_weak_lensing.pdf")
    build_fig2_boltzmann(ROOT / "paper" / "fig2_boltzmann_constraints.pdf")
