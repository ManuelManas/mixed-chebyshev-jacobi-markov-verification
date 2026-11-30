"""Exercise the two four-weight verification programs on the real certificate and altered copies."""
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


def run(script, source):
    return subprocess.run([sys.executable, "-B", str(script), str(source)],
                          text=True, capture_output=True)


def replace_once(text, before, after):
    if text.count(before) != 1:
        raise ValueError(f"expected a unique occurrence of {before!r}")
    return text.replace(before, after)


def main(source):
    research = Path(__file__).resolve().parent
    scripts = [research / "positividad_verificar.py", research / "check_four_weight_polynomials.py"]
    text = source.read_text(encoding="utf-8")
    # Mutations act on the literal tables. The same source can be the archived
    # appendix, the standalone certificate or the complete original v21 TeX.
    prefix, tables = text.rsplit("The positive constants and denominator data are", 1)
    prefix += "The positive constants and denominator data are"
    cases = [
        ("negative numerator coefficient", "(43736,", "(-43736,"),
        ("incorrect positive coefficient", "(43736,", "(43737,"),
        ("negative denominator shift", "(3,2)&1/15625&2,12,", "(3,2)&1/15625&-2,12,"),
        ("negative prefactor", "(3,2)&1/15625", "(3,2)&-1/15625"),
        ("duplicated numerator key", "P_{4,2}:", "P_{3,2}:"),
    ]
    for script in scripts:
        pristine = run(script, source)
        if pristine.returncode:
            raise RuntimeError(f"{script.name} rejected the original:\n{pristine.stderr}")
    with TemporaryDirectory() as directory:
        altered = Path(directory) / "altered.tex"
        for label, before, after in cases:
            altered.write_text(prefix + replace_once(tables, before, after), encoding="utf-8")
            for script in scripts:
                status = run(script, altered)
                if status.returncode == 0:
                    raise ValueError(f"{script.name} accepted the {label} mutation")
            print(f"{label}: rejected by both verification programs")
    print("Both programs accepted the original and rejected all five mutations.")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("Usage: python3 check_certificate_mutations.py certificate.tex")
    main(Path(sys.argv[1]).resolve())
