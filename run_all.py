"""Run the Python version of every example and save its figures and printed output in results/.

Usage:
    python run_all.py                          # all examples (about 10 minutes)
    python run_all.py main_Patch_NL Esercizio_10_bis   # only the scripts you name
"""
import contextlib
import io
import os
import runpy
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_FIG = os.path.join(HERE, "results", "figures")
OUT_TXT = os.path.join(HERE, "results", "output")

# (folder containing a Python/ subfolder, script name without .py)
SCRIPTS = [
    ("01_rigid_bar_spring/Esercizio_1", "Esercizio_1"),
    ("01_rigid_bar_spring/Esercizio_2", "Esercizio_2"),
    ("01_rigid_bar_spring/Esercizio_3", "Esercizio_3"),
    ("01_rigid_bar_spring/Esercizio_4", "Esercizio_4"),
    ("01_rigid_bar_spring/Esercizio_5", "Esercizio_5"),
    ("01_rigid_bar_spring/Esercizio_7", "Esercizio_7"),
    ("01_rigid_bar_spring/Esercizio_7", "Esercizio_7_bis"),
    ("01_rigid_bar_spring/Esercizio_8", "Esercizio_8"),
    ("01_rigid_bar_spring/Esercizio_9", "Esercizio_9"),
    ("02_bonet_truss_1dof/Esercizio_10", "Esercizio_10"),
    ("02_bonet_truss_1dof/Esercizio_10", "Esercizio_10_bis"),
    ("03_truss_elements/Esercizio_11", "Esercizio_11"),
    ("03_truss_elements/Esercizio_12", "Esercizio_12"),
    ("03_truss_elements/Esercizio_13", "Esercizio_13"),
    ("03_truss_elements/Esercizio_14", "Esercizio_14"),
    ("04_quad4_finite_strain", "main_Patch_NL"),
    ("04_quad4_finite_strain", "main_Mensola_NL"),
    ("04_quad4_finite_strain", "main_Rettangolo_NL"),
    ("04_quad4_finite_strain", "Confronto_lineare_Rettangolo"),
    ("04_quad4_finite_strain", "main_Mio_20_NL"),
    ("04_quad4_finite_strain", "Confronto_lineare_Mio_20"),
    ("05_hex8", "Test_mesh_H8"),
    ("05_hex8", "Test_k_el_H8"),
    ("05_hex8", "Test_k_el_H8_NL"),
    ("05_hex8", "main_Patch_H8"),
    ("05_hex8", "main_Patch_H8_NL"),
    ("05_hex8", "main_Mensola_H8"),
    ("05_hex8", "main_Mensola_H8_NL"),
    ("05_hex8", "Test_k_el_H8_MD"),
    ("05_hex8", "Gen_File_Cilindro_H8"),
    ("05_hex8", "main_Cilindro_H8_MD"),
    ("05_hex8", "Gen_File_Trave_H8"),
    ("05_hex8", "Confronto_MD_main_Barra_Flessione_H8_MD"),
    ("05_hex8", "main_Convergenza_Flessione_H8"),
    ("05_hex8", "Test_k_el_H8_EP"),
    ("05_hex8", "Gen_File_Trazione_H8_EP"),
    ("05_hex8", "main_Trazione_H8_EP"),
    ("05_hex8", "Test_k_el_pressione"),
    ("05_hex8", "Gen_File_Colonna_H8"),
    ("05_hex8", "main_Colonna_H8"),
]

LOCAL_MODULES = ["funzioni_fem", "funzioni_Q4_NL", "funzioni_H8", "funzioni_H8_MD",
                 "funzioni_H8_EP", "funzioni_pressione"]


def main():
    selected = SCRIPTS
    if len(sys.argv) > 1:
        selected = [s for s in SCRIPTS if s[1] in sys.argv[1:]]
    os.makedirs(OUT_FIG, exist_ok=True)
    os.makedirs(OUT_TXT, exist_ok=True)

    for folder, name in selected:
        count = [0]

        def save_instead_of_show(*args, **kwargs):
            count[0] += 1
            plt.gcf().savefig(os.path.join(OUT_FIG, f"{name}_{count[0]}.png"), dpi=150, bbox_inches="tight")
            plt.close("all")

        plt.show = save_instead_of_show
        py_dir = os.path.join(HERE, folder, "Python")
        sys.path.insert(0, py_dir)
        cwd = os.getcwd()
        os.chdir(py_dir)
        buf = io.StringIO()
        try:
            with contextlib.redirect_stdout(buf):
                runpy.run_path(os.path.join(py_dir, name + ".py"), run_name="__main__")
        finally:
            os.chdir(cwd)
            sys.path.remove(py_dir)
            for m in LOCAL_MODULES:          # every folder has its own copy of these modules
                sys.modules.pop(m, None)
        if buf.getvalue():
            with open(os.path.join(OUT_TXT, name + ".txt"), "w") as f:
                f.write(buf.getvalue())
        print(f"{name:45s} figures: {count[0]}")


if __name__ == "__main__":
    main()
