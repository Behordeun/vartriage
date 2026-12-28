"""The bundled ACMG SF v3.2 gene list matches the published list."""

from vartriage.filter.secondary_findings import SecondaryFindingsFilter

# Genes in Miller et al., Genet Med 2023 Table 1 that an earlier bundled copy missed.
_ADDED = {
    "ACVRL1",
    "BAG3",
    "CALM1",
    "CALM2",
    "CALM3",
    "DES",
    "ENG",
    "GAA",
    "HNF1A",
    "RBM20",
    "TMEM127",
    "TNNC1",
}
# Not on the v3.2 list; an earlier bundled copy included them.
_NOT_ON_LIST = {"POLD1", "POLE"}


def test_default_list_has_81_genes() -> None:
    assert SecondaryFindingsFilter().gene_count == 81


def test_default_list_includes_previously_missing_genes() -> None:
    sf = SecondaryFindingsFilter()
    assert all(sf.is_secondary_finding(g) for g in _ADDED)


def test_default_list_excludes_genes_not_on_v3_2() -> None:
    sf = SecondaryFindingsFilter()
    assert not any(sf.is_secondary_finding(g) for g in _NOT_ON_LIST)
