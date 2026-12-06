#!/usr/bin/env python3
"""Agent de caracterisation complete d'un piege a ions a electrodes de surface."""

import sys
import json
import argparse

import scipy.ndimage
sys.modules.setdefault("scipy.ndimage.interpolation", scipy.ndimage)

import numpy as np
import scipy.constants as ct

for _alias, _type in (("complex", complex), ("int", int), ("float", float)):
    if not hasattr(np, _alias):
        setattr(np, _alias, _type)

from electrode import System, PolygonPixelElectrode, euler_from_matrix

IONS = {
    "be9": 9, "mg25": 25, "ca40": 40, "sr88": 88, "yb171": 171, "ba138": 138,
}


def five_wire(edge, width, top, mid, bot):
    e, r, t, m, b = edge, width / 2, top + mid / 2, mid / 2, -bot - mid / 2
    electrodes = [
        ("tl", [[(-e, e), (-e, t), (-r, t), (-r, e)]]),
        ("tm", [[(-r, e), (-r, t), (r, t), (r, e)]]),
        ("tr", [[(r, e), (r, t), (e, t), (e, e)]]),
        ("bl", [[(-e, -e), (-r, -e), (-r, b), (-e, b)]]),
        ("bm", [[(-r, -e), (r, -e), (r, b), (-r, b)]]),
        ("br", [[(r, -e), (e, -e), (e, b), (r, b)]]),
        ("r", [[(-e, t), (-e, m), (e, m), (e, t)],
               [(-e, b), (e, b), (e, -m), (-e, -m)]]),
        ("c", [[(-e, m), (-e, -m), (e, -m), (e, m)]]),
    ]
    s = System([PolygonPixelElectrode(name=n, paths=list(map(np.array, p)))
                for n, p in electrodes])
    s["r"].rf = 1.
    return s


def build_trap(name, params):
    if name == "five_wire":
        return five_wire(**params)
    raise ValueError("unknown trap: %s" % name)


def load_geometry(path):
    with open(path) as f:
        spec = json.load(f)
    electrodes = []
    for e in spec["electrodes"]:
        electrodes.append(PolygonPixelElectrode(
            name=e["name"],
            paths=[np.array(p) for p in e["paths"]],
            dc=float(e.get("dc", 0.)),
            rf=float(e.get("rf", 0.)),
        ))
    names = [e.name for e in electrodes]
    if len(set(names)) != len(names):
        raise ValueError("duplicate electrode names in %s" % path)
    return System(electrodes)


def geometry_report(s):
    rows = []
    for e in s:
        rows.append({
            "name": e.name,
            "type": type(e).__name__,
            "dc": float(e.dc),
            "rf": float(e.rf),
        })
    return rows


def characterize(s, x0, axis, m, q, l, o):
    rf_scale = s.rf_scale(m, q, l, o)
    trap = s.minimum(x0, axis=axis)
    p_dc = float(np.asarray(s.electrical_potential(trap, "dc", 0)).ravel()[0])
    p_rf = float(np.asarray(s.pseudo_potential(trap, 0)).ravel()[0])
    f_dc = np.asarray(s.electrical_potential(trap, "dc", 1)).ravel()
    f_rf = np.asarray(s.pseudo_potential(trap, 1)).ravel()
    curves, modes_pp = s.modes(trap)
    freqs_pp = np.sqrt(q * curves / m) / (2 * np.pi * l)
    mu, b = s.mathieu(trap, scale=rf_scale, r=4, sorted=True)
    freqs_mathieu = mu[:3].imag * o / (2 * np.pi)
    modes_mathieu = b[len(b) // 2 - 3:len(b) // 2, :3].real
    bounded = bool(np.allclose(mu.real, 0))
    un = 1e-9
    se = un * s.individual_potential(trap, 1)[:, 0, :] / l
    noise_psd = (se ** 2).sum(0)
    sem = (np.dot(se, modes_pp) ** 2).sum(0)
    heating = {
        "ndot_per_s": [float(x) for x in sem * q ** 2 / (4 * m * ct.h * freqs_mathieu)],
        "se_times_f": [float(x) for x in sem * freqs_mathieu],
    }
    try:
        xs, xsp = s.saddle(trap + 1e-2 * trap[2], axis=axis)
        saddle = {
            "offset": [float(v) for v in (xs - trap)],
            "height_eV": float(np.asarray(xsp).ravel()[0] - (p_dc + p_rf)),
        }
    except Exception:
        saddle = None
    lines = []
    lines.append("parameters:")
    lines.append(" f=%.3g MHz, m=%.3g amu, q=%.3g qe, l=%.3g um, scale=%.3g V'/V_SI"
                 % (o / (2e6 * np.pi), m / ct.atomic_mass, q / ct.elementary_charge,
                    l / 1e-6, rf_scale))
    lines.append("coordinates:")
    lines.append(" trap center: %s (%s um)" % (trap, trap * l / 1e-6))
    lines.append("potential:")
    lines.append(" dc electrical: %.2g eV" % p_dc)
    lines.append(" rf pseudo: %.2g eV" % p_rf)
    if saddle is not None:
        lines.append(" saddle offset: %s (%s um)" % (saddle["offset"],
                     np.asarray(saddle["offset"]) * l / 1e-6))
        lines.append(" saddle height: %.2g eV" % saddle["height_eV"])
    else:
        lines.append(" saddle not found")
    lines.append("force (eV/l):")
    lines.append(" dc electrical: %s" % f_dc)
    lines.append(" rf pseudo: %s" % f_rf)
    lines.append("modes:")
    lines.append(" pp+dc normal curvatures: %s" % curves)
    lines.append(" motion is bounded: %s" % bounded)
    m4 = np.eye(4, 4)
    for nj, fj, mj in (("pseudopotential", freqs_pp, modes_pp),
                       ("mathieu", freqs_mathieu, modes_mathieu)):
        lines.append(" %s modes:" % nj)
        for ci, fi, mi in zip("abc", fj, mj.T):
            lines.append("  %s: %.4g MHz, %s" % (ci, fi / 1e6, mi))
        m4[:3, :3] = mj
        lines.append("  euler angles (rzxz): %s deg"
                     % np.rad2deg(np.array(euler_from_matrix(m4, "rzxz"))))
    lines.append(" heating for %.2g nV^2/Hz white uncorrelated on each electrode:" % (un / 1e-9))
    lines.append("  field-noise psd: %s V^2/(m^2 Hz)" % noise_psd)
    for ci, fi, semi in zip("abc", freqs_mathieu, sem):
        lines.append("  %s: ndot=%.4g /s, S_E*f=%.4g (V^2 Hz)/(m^2 Hz)"
                     % (ci, semi * q ** 2 / (4 * m * ct.h * fi), semi * fi))
    text_report = lines
    return {
        "trap_center": [float(v) for v in trap],
        "trap_center_um": [float(v * l / 1e-6) for v in trap],
        "dc_potential_eV": p_dc,
        "rf_pseudopotential_eV": p_rf,
        "dc_force_eV_per_l": [float(v) for v in f_dc],
        "rf_force_eV_per_l": [float(v) for v in f_rf],
        "saddle": saddle,
        "normal_curvatures": [float(c) for c in curves],
        "pseudopotential_modes_MHz": [float(f / 1e6) for f in freqs_pp],
        "pseudopotential_mode_axes": [[float(v) for v in row] for row in modes_pp],
        "mathieu_modes_MHz": [float(f / 1e6) for f in freqs_mathieu],
        "mathieu_mode_axes": [[float(v) for v in row] for row in modes_mathieu.T],
        "mathieu_bounded": bounded,
        "field_noise_psd_V2_m2_Hz": [float(v) for v in noise_psd],
        "heating": heating,
        "text_report": text_report,
    }


def main():
    ap = argparse.ArgumentParser(description="Caracterise entierement un piege a ions.")
    ap.add_argument("--trap", default="five_wire")
    ap.add_argument("--geometry",
                    help="fichier JSON decrivant les electrodes (remplace --trap)")
    ap.add_argument("--axis", default="1,2",
                    help="axes de recherche du minimum, ex. '1,2' ou '0,1,2'")
    ap.add_argument("--edge", type=float, default=5.)
    ap.add_argument("--width", type=float, default=2.)
    ap.add_argument("--top", type=float, default=1.)
    ap.add_argument("--mid", type=float, default=1.)
    ap.add_argument("--bot", type=float, default=1.)
    ap.add_argument("--ion", default="mg25", choices=sorted(IONS))
    ap.add_argument("--rf-voltage", type=float, default=20., help="V crête RF")
    ap.add_argument("--rf-freq-mhz", type=float, default=100.)
    ap.add_argument("--length-um", type=float, default=30., help="echelle de longueur")
    ap.add_argument("--json", help="fichier de sortie JSON")
    ap.add_argument("--markdown", help="fichier de sortie Markdown")
    args = ap.parse_args()

    l = args.length_um * 1e-6
    o = 2 * np.pi * args.rf_freq_mhz * 1e6
    m = IONS[args.ion] * ct.atomic_mass
    q = ct.elementary_charge

    if args.geometry:
        s = load_geometry(args.geometry)
    else:
        s = build_trap(args.trap, dict(edge=args.edge, width=args.width,
                                       top=args.top, mid=args.mid, bot=args.bot))
    rf_scale = s.rf_scale(m, q, l, o)
    for e in s:
        if e.rf:
            e.rf = e.rf * args.rf_voltage * rf_scale

    axis = tuple(int(a) for a in args.axis.split(","))
    x0 = s.minimum((0, 0, 1.), axis=axis)
    result = characterize(s, x0, axis, m, q, l, o)
    result["geometry"] = geometry_report(s)
    result["operating_point"] = {
        "ion": args.ion, "mass_amu": IONS[args.ion], "charge_e": q / ct.elementary_charge,
        "rf_voltage_V": args.rf_voltage, "rf_freq_MHz": args.rf_freq_mhz,
        "length_scale_um": args.length_um,
    }

    for line in result["text_report"]:
        print(line)

    if args.json:
        with open(args.json, "w") as f:
            json.dump(result, f, indent=2)
        print("JSON ecrit dans %s" % args.json)
    if args.markdown:
        with open(args.markdown, "w") as f:
            f.write("# Rapport de caracterisation du piege\n\n")
            f.write("## Point de fonctionnement\n\n")
            f.write("```json\n%s\n```\n\n" % json.dumps(result["operating_point"], indent=2))
            f.write("## Geometrie\n\n| electrode | type | dc (V) | rf |\n|---|---|---|---|\n")
            for g in result["geometry"]:
                f.write("| %s | %s | %g | %g |\n" % (g["name"], g["type"], g["dc"], g["rf"]))
            f.write("\n## Analyse complete\n\n```\n")
            f.write("\n".join(result["text_report"]))
            f.write("\n```\n")
        print("Markdown ecrit dans %s" % args.markdown)


if __name__ == "__main__":
    main()
