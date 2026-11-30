#!/usr/bin/env python3
"""Recalculate recorded Wald statistics using Python's standard library.

Usage: python3 verify_wald.py
Reads core_inputs.json next to this script; does not read or overwrite RDS files.
All eight r/V inputs are decoded from saved model RDS files. MAF objects were
re-created on 2026-11-23 from stored LDSC objects. Holm families are separated
by specification: six baseline contrasts and six MAF contrasts.
"""
import json
import math
from pathlib import Path


def bilinear(x, v, y):
    return sum(x[i] * v[i][j] * y[j] for i in range(3) for j in range(3))


def wald2(d, omega):
    a, b = omega[0]
    c, e = omega[1]
    determinant = a * e - b * c
    if a <= 0 or e <= 0 or determinant <= 0:
        raise ValueError("Nonpositive contrast covariance")
    q = (e*d[0]**2 - (b+c)*d[0]*d[1] + a*d[1]**2) / determinant
    return q, math.exp(-q / 2)  # exact survival function for chi-square, df=2


def holm(ps):
    adjusted = [0.0] * len(ps)
    last = 0.0
    for rank, index in enumerate(sorted(range(len(ps)), key=ps.__getitem__)):
        last = max(last, min(1.0, (len(ps) - rank) * ps[index]))
        adjusted[index] = last
    return adjusted


def evaluate(data):
    c = [[1, -1, 0], [1, 0, -1]]
    contrasts = c + [[0, 1, -1]]
    labels = ["ENDO-ADENO", "ENDO-NOADENO", "ADENO-NOADENO"]
    omnibus, pairwise = [], []
    for item in data["matrix_inputs"]:
        r, v = item["r"], item["V"]
        if len(r) != 3 or len(v) != 3 or any(len(row) != 3 for row in v):
            raise ValueError("Wrong dimensions")
        if not all(math.isfinite(x) for x in r + [x for row in v for x in row]):
            raise ValueError("Nonfinite input")
        if max(abs(v[i][j]-v[j][i]) for i in range(3) for j in range(3)) > 1e-14:
            raise ValueError("Asymmetric covariance")
        omega = [[bilinear(a, v, b) for b in c] for a in c]
        d = [sum(a[i]*r[i] for i in range(3)) for a in c]
        q, p = wald2(d, omega)
        ref = item["S2B_reference"]
        # Allow the displayed rounding of Q and P in the archived S2B.
        passed = abs(q-ref["Q"]) < 5.1e-7 and abs(p-ref["P"]) < 5.1e-9
        omnibus.append({"result":item["result"], "outcome":item["outcome"],
                        "specification":item["specification"], "blocks":item["blocks"],
                        "Q":q, "df":2, "P":p,
                        "S2B_Q":ref["Q"], "S2B_P":ref["P"],
                        "abs_Q_difference":abs(q-ref["Q"]),
                        "abs_P_difference":abs(p-ref["P"]),
                        "within_S2B_rounding":passed})
        if item["specification"] in ["baseline", "maf05"]:
            for label, a in zip(labels, contrasts):
                delta = sum(a[i]*r[i] for i in range(3))
                se = math.sqrt(bilinear(a, v, a))
                z = delta / se
                p_pair = math.erfc(abs(z)/math.sqrt(2))
                pairwise.append({"outcome":item["outcome"],
                                 "specification":item["specification"], "contrast":label,
                                 "delta":delta, "SE":se, "Z":z, "P":p_pair})
    for specification in ["baseline", "maf05"]:
        family = [x for x in pairwise if x["specification"] == specification]
        if len(family) != 6:
            raise ValueError("Each Holm family must contain six contrasts")
        for row, hp in zip(family, holm([x["P"] for x in family])):
            row["Holm_P_6"] = hp
    references = {(x["specification"], x["outcome"], x["contrast"]): x
                  for x in data["S2C_references"]}
    for row in pairwise:
        ref = references[(row["specification"], row["outcome"], row["contrast"])]
        row["S2C_P"] = ref["P"]
        row["S2C_Holm_P_6"] = ref["Holm_P_6"]
        row["abs_P_difference"] = abs(row["P"]-ref["P"])
        row["abs_Holm_difference"] = abs(row["Holm_P_6"]-ref["Holm_P_6"])
        row["within_S2C_P_rounding"] = (row["abs_P_difference"] < 5.1e-9
                                         and row["abs_Holm_difference"] < 5.1e-9)
    return {"omnibus":omnibus, "pairwise":pairwise,
            "Holm_family_definition":"Six contrasts across both outcomes, separately for baseline and MAF specifications"}


if __name__ == "__main__":
    data = json.loads(Path(__file__).with_name("core_inputs.json").read_text(encoding="utf-8"))
    result = evaluate(data)
    print(json.dumps(result, ensure_ascii=False, indent=2))
    if not all(row["within_S2B_rounding"] for row in result["omnibus"]):
        raise SystemExit("A saved-matrix result differs from S2B beyond displayed rounding")
    if not all(row["within_S2C_P_rounding"] for row in result["pairwise"]):
        raise SystemExit("A pairwise result differs from S2C beyond displayed rounding")
