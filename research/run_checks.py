"""Run the historical suites and the independent referee checks on this release."""
from pathlib import Path
import subprocess
import sys

root = Path(__file__).resolve().parent
source = root.parent / "Jacobi_Mixed_PBF_2026-11-30_v21.tex"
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


new_suites = ('verificar_puente', 'obstruccion_razon', 'menor_inicial', 'cota_cauchy', 'chebyshev_retornos', 'check_certificate_tables', 'check_lima_polynomials')


def main():
    if source.read_bytes() != (root / "manuscript_under_test.tex").read_bytes():
        raise ValueError("La copia de la fuente empleada por las pruebas difiere del manuscrito.")
    logs = root / "results"
    logs.mkdir(exist_ok=True)
    for name in historical_suites + audit_suites + new_suites:
        script = root / (name + ".py")
        if name in audit_suites:
            script = root / "auditoria_v05" / (name + ".py")
        args = [sys.executable, "-B", str(script)]
        if name == "positividad_verificar":
            args.append(str(source))
        result = subprocess.run(args, cwd=root, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        (logs / (name + ".txt")).write_bytes(result.stdout)
        if result.returncode:
            sys.stdout.buffer.write(result.stdout)
            sys.exit(result.returncode)
        print(f"{name} PASS", flush=True)


if __name__ == "__main__":
    main()
