#!/usr/bin/env python3
"""Exercise the standalone SIMC physics_angles routine with gfortran."""

import argparse
import math
from pathlib import Path
import re
import subprocess
import tempfile
from typing import NamedTuple


REPO = Path(__file__).resolve().parents[1]
DRIVER = """
program run_angles
    implicit none
    real(kind=8) :: theta0, phi0, dx, dy, theta, phi
    integer :: status

    do
        read(*, *, iostat=status) theta0, phi0, dx, dy
        if (status < 0) exit
        if (status /= 0) stop 1
        call physics_angles(theta0, phi0, dx, dy, theta, phi)
        write(*, '(A,2(1X,ES25.17E3))') 'angles', theta, phi
    end do
end program run_angles
"""


class Case(NamedTuple):
    name: str
    theta0: float
    phi0: float
    dx: float
    dy: float
    arm: int
    ordinary: bool = False


def cases():
    # These centers give a y crossing at dy = -arm / 4.
    theta0 = math.atan(0.25)
    for arm, phi0 in ((1, math.pi / 2), (-1, 3 * math.pi / 2)):
        name = "positive-y arm" if arm > 0 else "negative-y arm"
        crossing = -arm * 0.25
        slopes = (
            ("ordinary +dx", 0.04, 0.015, True),
            ("ordinary -dx", -0.04, -0.015, True),
            ("central +0 dx", 0.0, 0.0, True),
            ("central -0 dx", -0.0, 0.0, True),
            ("crossed +dx", 0.04, crossing - arm * 0.05, False),
            ("crossed -dx", -0.04, crossing - arm * 0.05, False),
            ("crossed +0 dx", 0.0, crossing - arm * 0.05, False),
            ("crossed -0 dx", -0.0, crossing - arm * 0.05, False),
            ("positive x axis", 0.04, crossing, False),
            ("negative x axis", -0.04, crossing, False),
            ("near crossing before", 1e-10, crossing + arm * 1e-10, True),
            ("near crossing after", -1e-10, crossing - arm * 1e-10, False),
            ("near zero dx before", -1e-15, crossing + arm * 0.05, True),
            ("near zero dx after", 1e-15, crossing - arm * 0.05, False),
        )
        for label, dx, dy, ordinary in slopes:
            yield Case(f"{name}, {label}", theta0, phi0, dx, dy, arm, ordinary)
        for dx in (0.0, -0.0):
            yield Case(f"{name}, beam axis dx={dx}", 0.0, phi0, dx, 0.0, arm)
            yield Case(
                f"{name}, crossing on the beam axis dx={dx}",
                theta0, phi0, dx, crossing, arm,
            )
        # This slope pair can round the normalized z component above one.
        yield Case(f"{name}, polar roundoff at the beam axis",
                   math.atan(1 / 64), phi0, 0.0, -arm / 64, arm)
        yield Case(f"{name}, near wrap boundary", 0.0, phi0, 0.04, -1e-20, arm)


def read_source(filename, revision):
    if revision is None:
        return (REPO / filename).read_text()
    return subprocess.check_output(
        ["git", "show", f"{revision}:{filename}"], cwd=REPO, text=True
    )


def run_fortran(samples, revision):
    source = read_source("event.f", revision)
    routine = re.search(
        r"^[ \t]+subroutine[ \t]+physics_angles\([^\n]+\n.*?^[ \t]+end[ \t]*$",
        source,
        re.IGNORECASE | re.MULTILINE | re.DOTALL,
    )
    if routine is None:
        raise RuntimeError("Could not extract physics_angles from event.f")

    with tempfile.TemporaryDirectory() as directory:
        work = Path(directory)
        (work / "physics_angles.f").write_text(routine[0] + "\n")
        (work / "constants.inc").write_text(read_source("constants.inc", revision))
        (work / "driver.f90").write_text(DRIVER)
        subprocess.run(
            [
                "gfortran", "-O", "-ffixed-line-length-132", "-ff2c",
                "-fno-automatic", "-fdefault-real-8", "physics_angles.f",
                "driver.f90", "-o", "run_angles",
            ],
            cwd=work,
            check=True,
        )
        inputs = "".join(
            f"{case.theta0:.17e} {case.phi0:.17e} {case.dx:.17e} {case.dy:.17e}\n"
            for case in samples
        )
        result = subprocess.run(
            [str(work / "run_angles")], input=inputs, text=True,
            capture_output=True, check=True,
        )

    angles = [
        tuple(map(float, line.split()[1:]))
        for line in result.stdout.splitlines()
        if line.startswith("angles ")
    ]
    if len(angles) != len(samples):
        raise RuntimeError(f"Unexpected driver output:\n{result.stdout}\n{result.stderr}")
    return angles


def expected_angles(case):
    # Rotate the local track vector into the lab about the x axis.
    angle = -case.arm * case.theta0
    cosine = math.cos(angle)
    sine = math.sin(angle)
    x = case.dx
    y = cosine * case.dy - sine
    z = sine * case.dy + cosine
    transverse = math.hypot(x, y)
    theta = math.atan2(transverse, z)
    if transverse == 0.0:
        phi = case.phi0
    else:
        phi = math.atan2(y, x) % math.tau
        if phi == math.tau:
            phi = 0.0
    return theta, phi, y


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--revision", help="Git revision to test instead of the working tree")
    args = parser.parse_args()
    samples = list(cases())
    actual = run_fortran(samples, args.revision)
    failed = 0
    print(f"Testing {args.revision or 'working tree'}")
    for case, (theta, phi) in zip(samples, actual):
        expected_theta, expected_phi, y = expected_angles(case)
        problems = []
        # acos loses precision near the beam axis, even for a correct vector.
        if not math.isclose(theta, expected_theta, abs_tol=3e-8, rel_tol=0.0):
            problems.append(f"theta={theta:.17g}, expected {expected_theta:.17g}")
        if not 0.0 <= phi < math.tau:
            problems.append(f"phi={phi:.17g} outside [0, 2*pi)")
        # The rotated y can differ by an ulp near the crossing. Angle agreement
        # is checked modulo one turn so a value near 2*pi can agree with zero.
        phi_tolerance = 2e-7 if 0.0 < math.hypot(case.dx, y) < 1e-8 else 1e-12
        if math.isfinite(phi):
            difference = math.remainder(phi - expected_phi, math.tau)
            if abs(difference) > phi_tolerance:
                problems.append(f"phi={phi:.17g}, expected {expected_phi:.17g}")
        if case.ordinary:
            legacy_phi = math.atan(y / case.dx) if case.dx != 0.0 else case.phi0
            if case.dx != 0.0:
                if legacy_phi <= 0.0:
                    legacy_phi += math.pi
                if case.arm < 0:
                    legacy_phi += math.pi
            if not math.isclose(phi, legacy_phi, abs_tol=phi_tolerance, rel_tol=0.0):
                problems.append(f"phi={phi:.17g}, legacy value {legacy_phi:.17g}")

        if problems:
            failed += 1
            print(f"FAIL {case.name} ({', '.join(problems)})")
        else:
            print(f"PASS {case.name}")
    print(f"{len(samples) - failed}/{len(samples)} cases passed")
    return int(failed != 0)


if __name__ == "__main__":
    raise SystemExit(main())
