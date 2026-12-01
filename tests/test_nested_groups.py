"""Groupes DIA-NN emboîtés : deux Protein.Group de même 1re accession (P1 et P1;P9).

Le `name` de Deimos (1re accession) se répète alors, et Deimos suffixe ces
identifiants dans matrices/ (P1_1, P1_2). La lecture biologique perdait ces
protéines : drop_duplicates sur `name` gardait un seul des deux groupes, et la
recherche par jeton ne retrouvait pas les identifiants suffixés (projet Tolc :
programmes sur 370 des 422 protéines sélectionnées, les 52 manquantes étant
exactement celles à `name` partagé).
"""
import glob
import os

import pandas as pd

import io_layer
from reading.io import _de_ids, load_run
from reading_fixture import make_deimos_run


def _nest(root):
    """Transforme deux protéines sélectionnées en groupes emboîtés de même tête,
    dans le classeur ET dans matrices/ (identifiants suffixés + Protein.Group,
    comme export_matrices de Deimos)."""
    x = glob.glob(os.path.join(root, "ProteomicAnalysis_Results*.xlsx"))[0]
    sheets = pd.read_excel(x, sheet_name=None)
    de = sheets["Differential_Expression"]
    c = [k[:-5] for k in de.columns if k.endswith("_diff")][0]
    sel = de.index[(de[c + "_p.adj"] < 0.05) & (de[c + "_diff"].abs() >= 1)][:2]
    a, b = sel
    head = de.at[a, "name"]
    de.at[b, "Protein.Group"] = f"{head};PNEST9"
    de.at[b, "name"] = head
    li = sheets["Log2_Impute"]
    li.at[b, "Protein.Group"] = de.at[b, "Protein.Group"]
    with pd.ExcelWriter(x, engine="openpyxl") as w:
        for n, d in sheets.items():
            d.to_excel(w, sheet_name=n, index=False)
    mp = os.path.join(root, "matrices", "log2_imputed.tsv")
    m = pd.read_csv(mp, sep="\t")
    m.insert(1, "Protein.Group", de["Protein.Group"].values)
    m.at[a, "protein"] = f"{head}_1"
    m.at[b, "protein"] = f"{head}_2"
    m.to_csv(mp, sep="\t", index=False)
    return x, de.at[a, "Protein.Group"], de.at[b, "Protein.Group"]


def test_de_ids_are_unique_for_nested_groups():
    comp = pd.DataFrame({"name": ["P1", "P1", "P2"], "Protein.Group": ["P1", "P1;P9", "P2"]})
    assert list(_de_ids(comp)) == ["P1", "P1;P9", "P2"]
    # sans name : tête du Protein.Group, remplacée aussi quand elle est partagée
    assert list(_de_ids(comp.drop(columns="name"))) == ["P1", "P1;P9", "P2"]


def test_nested_groups_keep_their_abundances(tmp_path):
    root = make_deimos_run(str(tmp_path / "run"), ["Ctrl", "A", "B"], go=False)
    x, pg_a, pg_b = _nest(root)
    stats = io_layer.load_stats(x)
    rule = io_layer.selection_rule(io_layer.read_manifest(x))
    run = load_run(stats, x, rule, io_layer.read_manifest(x), verbose=False)
    assert len(run.de) == len(stats.comp)                  # aucun groupe abandonné
    assert {pg_a, pg_b} <= set(run.de["Protein.Group"])
    ids = run.de.set_index("Protein.Group").loc[[pg_a, pg_b], "protein"].tolist()
    assert ids[0] != ids[1]
    assert set(ids) <= set(run.abundance.index)            # abondances retrouvées
    m = pd.read_csv(os.path.join(root, "matrices", "log2_imputed.tsv"), sep="\t")
    cols = list(run.abundance.columns)
    for pg, pid in zip((pg_a, pg_b), ids):
        exp = m.loc[m["Protein.Group"] == pg, cols].iloc[0].to_numpy(float)
        assert (abs(run.abundance.loc[pid].to_numpy(float) - exp) < 1e-9).all()
