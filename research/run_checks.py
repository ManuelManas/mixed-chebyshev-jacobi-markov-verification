"""Reproduce the checks with Python 3.9+ and the standard library."""
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import subprocess
import sys

root = Path(__file__).resolve().parent
certificate = root.parent / "tables/Tables.tex"
historical_suites = (
    "check_example", "check_exact_region", "check_label_orders", "check_connection",
    "check_asymptotic_exponents", "check_new", "check_v07", "check_v08", "check_v09",
    "region_pruebas", "positividad_certificados", "positividad_mixta", "positividad_verificar",
    "probabilidad", "cheb_comprobaciones", "check_bounded", "regiones",
    "acotacion_independiente", "probabilidad_v10",
)
audit_suites = (
    "cuatro_pesos", "fronteras", "retornos", "contraste_conexion",
    "controles_v14", "contraste_clasificacion",
)
new_suites = (
    "verificar_puente", "obstruccion_razon", "menor_inicial", "cota_cauchy",
    "chebyshev_retornos", "check_certificate_tables", "check_lima_polynomials",
    "check_four_weight_polynomials", "check_certificate_mutations", "check_eventual",
)
algorithm_suites = ("test_signs", "finite_band", "near_resonance", "shifted_minors", "boundedness", "threshold_23", "endpoint")
algorithm_suites += ("local_rows", "check_rigidity", "check_regions", "audit_positivity", "audit_pineiro", "audit_returns", "audit_rows", "audit_family", "check_delivery", "check_coefficients")
logs = root / "results"


def check(name):
    script = (root / "auditoria_v05" if name in audit_suites else root) / (name + ".py")
    args = [sys.executable, "-B", str(script)]
    if name in ("positividad_verificar", "check_certificate_tables", "check_four_weight_polynomials", "check_certificate_mutations"):
        args.append(str(certificate))
    if name in ("finite_band", "local_rows"):
        args.append("--check")
    result = subprocess.run(args, cwd=root, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    (logs / (name + ".txt")).write_bytes(result.stdout)
    if result.returncode:
        raise RuntimeError(name + " failed\n" + result.stdout.decode(errors="replace"))


def main():
    if not __debug__ or sys.version_info < (3, 9):
        raise SystemExit("Use Python 3.9 or later with assertions enabled.")
    assert certificate.is_file()
    logs.mkdir(exist_ok=True)
    # The independent checks access only the source modules and their own logs.
    # Run the earlier suites in the established sequence for reproducibility.
    with ThreadPoolExecutor(max_workers=3) as pool:
        tasks = {name: pool.submit(check, name) for name in algorithm_suites}
        for name in historical_suites + audit_suites + new_suites:
            check(name)
            print(f"{name} PASS", flush=True)
        for name in algorithm_suites:
            tasks[name].result()
            print(f"{name} PASS", flush=True)
    names=historical_suites + audit_suites + new_suites + algorithm_suites
    (logs / "all_checks.txt").write_text("".join(f"{n} PASS\n" for n in names))
    print(len(names), "test suites passed.")


if __name__ == "__main__":
    main()
