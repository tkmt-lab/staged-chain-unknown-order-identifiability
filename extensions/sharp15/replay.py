"""Verify and replay the finite certificates in a newly created working directory."""
import argparse
from fractions import Fraction
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import shutil
import subprocess
import sys
import tarfile


def unpack(package, work, inventory):
    archive = package / inventory["archive"]["name"]
    members = {row["member"]: row for row in inventory["members"]}
    def verify(data, row):
        if len(data) != row["bytes"] or hashlib.sha256(data).hexdigest() != row["sha256"]:
            raise ValueError(f"Integrity check failed for {row.get('member', archive.name)}")
    verify(archive.read_bytes(), inventory["archive"])
    with tarfile.open(archive, "r:gz") as tar:
        for member in tar:
            path = PurePosixPath(member.name)
            if not member.isfile() or path.is_absolute() or ".." in path.parts:
                raise ValueError(f"Unexpected archive member {path}")
            record = members.pop(member.name)
            data = tar.extractfile(member).read()
            verify(data, record)
            target = work / path
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(data)
    if members:
        raise ValueError("Archive incomplete")


def center_ratio(terms, coordinates):
    # Clear the same positive denominator from every term, one variable at a time.
    # Pair the signed evaluation with the sum of absolute monomial contributions.
    sums = {tuple(key): (v, abs(v)) for key, v in terms}
    for value in coordinates:
        degree = max(key[0] for key in sums)
        weights = [value.numerator**j * value.denominator**(degree-j) for j in range(degree+1)]
        reduced = {}
        for (power, *rest), (signed, absolute) in sums.items():
            key = tuple(rest)
            a, b = reduced.get(key, (0, 0))
            w = weights[power]
            reduced[key] = a + w*signed, b + abs(w)*absolute
        sums = reduced
    a, b = sums[()]
    return Fraction(abs(a), b)


def check_projection_record(record):
    # Bounds from the two stored Newton polygons and the reported local lengths.
    # Reconstructing the polygons themselves needs the integer projections.
    left, right = record["inner_exact_edges"]
    def bound(key):
        a, b = left[key], right[key]
        def slopes(hull):
            return [(Fraction(y-v, u-x), u-x) for (x,y),(u,v) in zip(hull,hull[1:])]
        return (left["k_degree"]*b[-1][1] + right["k_degree"]*a[-1][1]
                + sum(n*m*min(x,y) for x,n in slopes(a) for y,m in slopes(b)))
    exact = record["outer_first_exact"]
    lengths = exact["local_contributions_degree_multiplicity_bound"]
    orders = {"ord_h": bound("h_zero_hull"), "degree": -bound("h_infinity_hull"),
              "ord_h_plus_one": 400*(left["k_degree"]+right["k_degree"])
                                + sum(int(weighted) for _,_,weighted in lengths)}
    assert orders == record["outer_mod_p"][0]
    assert all(exact[key] == value for key,value in orders.items())
    assert record["inner_CRT_bits"] > 1 + max(record["inner_bounds_bits"])
    print("Outer degree and orders at 0 and -1 from recorded data:",
          exact["degree"], exact["ord_h"], exact["ord_h_plus_one"])


def prepare_programs(work, lower, candidate, unequal, polys):
    """Bind the archived programs to their inputs in a separate execution directory."""
    programs = work / "programs"
    programs.mkdir()
    projection = programs / unequal.name
    shutil.copytree(unequal, projection)

    def bind_directory(source, target, variable, inputs):
        lines = source.read_text().splitlines(keepends=True)
        index, = [i for i, line in enumerate(lines)
                  if line.partition("=")[0].strip() == variable and "=" in line]
        relative = os.path.relpath(inputs, target.parent)
        lines[index] = f"{variable} = Path(__file__).resolve().parent / {relative!r}\n"
        target.write_text("".join(lines))

    witness = programs / "independent.py"
    bind_directory(lower / witness.name, witness, "BASE", candidate)
    reduction = projection / "check_reduction.py"
    bind_directory(unequal / reduction.name, reduction, "SOURCE", polys)

    # Retain the four original digests in the optional full-projection driver.
    driver = projection / "reproduce-packet.sh"
    lines = driver.read_text().splitlines(keepends=True)
    first, = [i for i, line in enumerate(lines) if "sha256sum -c <<'CHECK_INPUT'" in line]
    end = lines.index("CHECK_INPUT\n", first + 1)
    lines[first] = f"(cd \"$here/../../{polys.name}\" && sha256sum -c <<'CHECK_INPUT'\n"
    names = set()
    for i in range(first + 1, end):
        digest, path = lines[i].split()
        name = Path(path).name
        assert name not in names and hashlib.sha256((polys / name).read_bytes()).hexdigest() == digest
        names.add(name)
        lines[i] = f"{digest}  {name}\n"
    assert names == {"F5.json", "W5_1.json", "W5_2.json", "W5_3.json"}
    driver.write_text("".join(lines))
    return witness, projection


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("work", type=Path, help="new directory for evidence and replay outputs")
    work = ap.parse_args().work.resolve()
    work.mkdir(parents=True, exist_ok=False)
    package = Path(__file__).resolve().parent
    inventory = json.loads((package/"INVENTORY.json").read_bytes())
    if inventory["input_revision"] != "697555430c19bf926c8456950bfd8981ff6dc427":
        raise ValueError("Unexpected source revision in INVENTORY.json")
    unpack(package, work, inventory)
    print("Archive and all member sizes and hashes match.", flush=True)
    base = work
    lower = base/"witness-certificate"
    candidate = base/"cyclic-witness"
    same = base/"equal-susceptibility-matrix"
    unequal = base/"unequal-susceptibility-hne0"
    polys = base/"contact-polynomials"
    witness, projection = prepare_programs(work, lower, candidate, unequal, polys)
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    env.pop("PYTHONOPTIMIZE", None)
    def run(path, *args):
        return subprocess.check_output([sys.executable, "-B", path, *args], cwd=work, env=env)
    def load(path):
        return json.loads(path.read_bytes())
    frozen = load(lower/"stage1-results.json")
    data = json.loads(run(witness))
    assert data["status"] == "PASS" and data["checks"] == frozen["checks"]
    output = work/"cycle.json"
    run(candidate/"check_cycle.py", candidate/"CANDIDATE.json", output)
    original = load(candidate/"evidence/replay/CHECK.json")
    current = load(output)
    volatile = {"start", "end", "seconds", "rss_KiB"}
    assert {k:v for k,v in current.items() if k not in volatile} == {
        k:v for k,v in original.items() if k not in volatile}
    print("Witness: identical interval records", len(data["checks"]),
          "and cyclic realization; order-18 difference", data["checks"]["exact_formula_jet18_difference"]["approx"])
    assert run(same/"check.py") == (same/"CHECK.json").read_bytes()
    print("Equal initial S, order 18: all 84 entries and the sign identity match.")
    rows = run(base/"equal-susceptibility-order17/check.py").decode()
    assert [int(row.split()[1]) for row in rows.splitlines()] == [1,2,4,7,11]
    print("Equal initial S, order 17: n, operator order, polynomial, gcd")
    print(rows.rstrip())
    print(run(projection/"check_reduction.py").decode().strip())
    check_projection_record(load(unequal/"RESULT.json"))
    print(run(projection/"match_lifts.py", unequal/"RESULT.json").decode().strip())
    h,k,r = map(Fraction, load(candidate/"CANDIDATE.json")["center"])
    for i, name in enumerate(["F5.json", "W5_1.json", "W5_2.json", "W5_3.json"]):
        terms = load(polys/name)["coefficients"]
        right = center_ratio(terms, (h,k,r/(1+h)))
        control = center_ratio(terms, (h,k,r))
        assert (right < Fraction(1,10**180) if i < 3 else right > Fraction(1,10**9))
        assert control > Fraction(1,10**12)
        print(f"F{i} at decimal center: normalized residual {float(right):.6e}, raw-r control {float(control):.6e}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    main()
