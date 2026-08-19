"""
colrfinder.data
================
Embedded reference data used by the pipeline. ColRfinder is colistin-only:

  GENE_LIST_DATA     organism -> [gene, ...]           (colistin-associated genes)
  EXCLUSION_COLISTIN organism -> [element_symbol, ...]  (benign/exclude list)

To add a new organism or exclusion entry, edit the dicts below directly.
"""

from __future__ import annotations

import sys

# ===========================================================================
# Gene list (colistin only)
# ===========================================================================
# Format: { "Organism": ["gene", ...] }
# Organism names must match exactly what the user passes to --organism.
# ===========================================================================
GENE_LIST_DATA: dict[str, list[str]] = {
    "Acinetobacter_baumannii": [
        "lpxA",
        "lpxC",
        "pmrA",
        "pmrB",
        "pmrC",
    ],
    "Klebsiella_pneumoniae": [
        "arnC",
        "crrB",
        "lapB",
        "lpxM",
        "mgrB",
        "phoP",
        "phoQ",
        "pmrA",
        "pmrB",
    ],
    # ---- add more organisms below ----
}

# ===========================================================================
# Colistin exclusion list
# ===========================================================================
# Format: { "Organism": ["Element_symbol", ...] }
# All three disruption suffix variants (_disrupted/_absent/_disruption) are
# normalised at runtime -- use any form you like here.
# ===========================================================================
EXCLUSION_COLISTIN: dict[str, list[str]] = {
    "Klebsiella_pneumoniae": [
        "acrR_R10S", "acrR_S215P", "acrR_S215T", "acrR_TLKE144DEL", "acrR_V165I",
        "acrR_Y114F", "acrR_disrupted",
        "arnC_A115E", "arnC_A249T", "arnC_A32T", "arnC_L253M", "arnC_R326H",
        "arnC_S30T", "arnC_T139S", "arnC_T59A", "arnC_V286I",
        "baeS_A103S", "baeS_A103T", "baeS_A163V", "baeS_A419V", "baeS_A98G",
        "baeS_D102G", "baeS_D106N", "baeS_DAA102GPMEGQG", "baeS_F3L", "baeS_H97Y",
        "baeS_K167R", "baeS_L366F", "baeS_L366H", "baeS_M1V", "baeS_P367A",
        "baeS_Q254STOP", "baeS_Q292H", "baeS_R118P", "baeS_R409Q", "baeS_S192N",
        "baeS_S357G", "baeS_T154S", "baeS_T403S", "baeS_V159M", "baeS_V173L",
        "baeS_disrupted",
        "blaSHV_A206T", "blaSHV_A86T", "blaSHV_C175T", "blaSHV_C241A",
        "blaSHV_G129A", "blaSHV_G259T", "blaSHV_T192DEL", "blaSHV_T200A",
        "blaSHV_T290A", "blaSHV_T47A", "blaSHV_disrupted",
        "cirA_D558N", "cirA_E289Q", "cirA_EN245DS", "cirA_EN466QD", "cirA_G324D",
        "cirA_I285M", "cirA_K162Q", "cirA_N219S", "cirA_N244G", "cirA_N42S",
        "cirA_Q562STOP", "cirA_S305N", "cirA_T172A", "cirA_T242R", "cirA_T586M",
        "cirA_V237I", "cirA_V439I", "cirA_V543M", "cirA_Y183W", "cirA_disrupted",
        "crrB_E47D", "crrB_G277E", "crrB_I27V", "crrB_I312N", "crrB_I66V",
        "crrB_K129E", "crrB_L173V", "crrB_L295F", "crrB_M45I", "crrB_Q239H",
        "crrB_Q287K", "crrB_Q296L", "crrB_Q99R", "crrB_T276A", "crrB_disrupted",
        "envZ_A443T", "envZ_I15T", "envZ_I258M", "envZ_K357R", "envZ_M441I",
        "envZ_M441V", "envZ_R350G", "envZ_R449K",
        "ftsI_A36T", "ftsI_I48V", "ftsI_L39M", "ftsI_Q403H", "ftsI_V332I",
        "ftsI_V375A",
        "gyrA_A855V", "gyrA_D445E", "gyrA_D87A", "gyrA_D87G", "gyrA_D87N",
        "gyrA_E874D", "gyrA_EE876AD", "gyrA_F862I", "gyrA_FA862IV", "gyrA_I872V",
        "gyrA_M209I", "gyrA_N645H", "gyrA_S83F", "gyrA_S83I", "gyrA_S83Y",
        "gyrA_T161I", "gyrA_T408A", "gyrA_T408V", "gyrA_T868I",
        "lamB_A21V", "lamB_A263S", "lamB_AF408MY", "lamB_D195G", "lamB_E230A",
        "lamB_E74D", "lamB_E96Q", "lamB_I199V", "lamB_L166I", "lamB_Q112E",
        "lamB_S101D", "lamB_SD182NN", "lamB_SG174KD", "lamB_T275S", "lamB_T395A",
        "lamB_TS395NT", "lamB_YAAK188FVKN", "lamB_disrupted",
        "lapB_A280T", "lapB_E277D", "lapB_G142S", "lapB_N212S", "lapB_N212T",
        "lapB_R204K", "lapB_S33N", "lapB_T265A", "lapB_TD265AE",
        "lpxM_A121E", "lpxM_F14L", "lpxM_F320Y", "lpxM_K290T", "lpxM_L47I",
        "lpxM_L54F", "lpxM_M126L", "lpxM_P321T", "lpxM_S253G", "lpxM_SK253GQ",
        "lpxM_T229S", "lpxM_Y80H", "lpxM_disrupted",
        "mdrA_A118G", "mdrA_A118S", "mdrA_A15S", "mdrA_A201S", "mdrA_A308G",
        "mdrA_A422S", "mdrA_A488V", "mdrA_A565S", "mdrA_A622S", "mdrA_A628T",
        "mdrA_A630G", "mdrA_A65P", "mdrA_D619T", "mdrA_E188D", "mdrA_E364D",
        "mdrA_F391Y", "mdrA_G169N", "mdrA_G282A", "mdrA_G409S", "mdrA_GV282AI",
        "mdrA_H248R", "mdrA_I36V", "mdrA_I477V", "mdrA_I77T", "mdrA_I88L",
        "mdrA_K563R", "mdrA_L42V", "mdrA_L514I", "mdrA_L603I", "mdrA_M485Q",
        "mdrA_P526G", "mdrA_Q436L", "mdrA_Q493P", "mdrA_R120K", "mdrA_R377H",
        "mdrA_RS382KA", "mdrA_S107D", "mdrA_S405A", "mdrA_S466N", "mdrA_T136V",
        "mdrA_T139S", "mdrA_T351S", "mdrA_T48D", "mdrA_T48N", "mdrA_V522M",
        "mdrA_Y520F", "mdrA_disrupted",
        "mgrB_M1V",
        "ompK35_A13S", "ompK35_A182S", "ompK35_A298G", "ompK35_D338A",
        "ompK35_E132K", "ompK35_EED256ENQG", "ompK35_G202C", "ompK35_G302S",
        "ompK35_H260Y", "ompK35_I183V", "ompK35_I241V", "ompK35_I311V",
        "ompK35_I74T", "ompK35_K28Q", "ompK35_KA341RE", "ompK35_L14V",
        "ompK35_MV39WS", "ompK35_R184H", "ompK35_S211G", "ompK35_S296A",
        "ompK35_T93P", "ompK35_disrupted",
        "ompK36_A233V", "ompK36_A93S", "ompK36_AGSL269FSGN",
        "ompK36_AGSL269FSGNGESDSIS", "ompK36_AL183T", "ompK36_AL233DK",
        "ompK36_D306N", "ompK36_D344E", "ompK36_D344K", "ompK36_D91N",
        "ompK36_EG308QNNFTGVN", "ompK36_FANKAQN274ESDSISG",
        "ompK36_GALSP182DM", "ompK36_H349C", "ompK36_H349R", "ompK36_HN349RK",
        "ompK36_HN349RR", "ompK36_I315L", "ompK36_I353V", "ompK36_KL231VP",
        "ompK36_L194Q", "ompK36_L205V", "ompK36_L225N", "ompK36_L307I",
        "ompK36_LG225TD", "ompK36_LGD225TDE", "ompK36_LSP184DEL", "ompK36_N221H",
        "ompK36_N239D", "ompK36_N276D", "ompK36_R236N", "ompK36_S346D",
        "ompK36_SK230N", "ompK36_SK230R", "ompK36_SSSD88GTDK", "ompK36_T192G",
        "ompK36_T258S", "ompK36_T86V", "ompK36_TAL192GWS", "ompK36_V178P",
        "ompK36_Y201F", "ompK36_Y210F", "ompK36_Y210W", "ompK36_disrupted",
        "oqxR_A140G", "oqxR_D95E", "oqxR_T142S", "oqxR_V113I", "oqxR_V130A",
        "oqxR_V137L", "oqxR_disrupted",
        "parC_A402P", "parC_D397E", "parC_D475E", "parC_E84K", "parC_G408A",
        "parC_L495Q", "parC_N304S", "parC_Q592R", "parC_S134N", "parC_S438D",
        "parC_S438N", "parC_S589G", "parC_S673N", "parC_S681A", "parC_S80I",
        "parC_S80R", "parC_VM678EA", "parC_disrupted",
        "phoP_R34K", "phoP_S72L",
        "phoQ_A106T", "phoQ_E112D", "phoQ_G150D", "phoQ_G465S", "phoQ_I139V",
        "phoQ_L163F", "phoQ_Q424P", "phoQ_Q482L", "phoQ_Q487E", "phoQ_Q92K",
        "phoQ_Q92R", "phoQ_R64K", "phoQ_T372S", "phoQ_V196I", "phoQ_disrupted",
        "pmrA_A217V", "pmrA_A41T", "pmrA_D149E", "pmrA_E199D", "pmrA_E57G",
        "pmrA_G144D", "pmrA_L140Q", "pmrA_M66I", "pmrA_N131D", "pmrA_N219H",
        "pmrA_S64A", "pmrA_S64T",
        "pmrB_A228T", "pmrB_A5V", "pmrB_ALNQLV129ALNQLV", "pmrB_E272Q",
        "pmrB_G273R", "pmrB_G358A", "pmrB_I242V", "pmrB_L213M", "pmrB_M175V",
        "pmrB_M285L", "pmrB_N105S", "pmrB_N244S", "pmrB_P344L", "pmrB_Q232E",
        "pmrB_Q336H", "pmrB_Q356R", "pmrB_R256G", "pmrB_T240M", "pmrB_T246A",
        "pmrB_T8N", "pmrB_TV246AI", "pmrB_V257A", "pmrB_V280L",
        "ramR_A19V", "ramR_A20D", "ramR_A37T", "ramR_A85S", "ramR_D152G",
        "ramR_D77H", "ramR_H186N", "ramR_I141T", "ramR_M1V", "ramR_N84D",
        "ramR_TLFRY43NAVSL", "ramR_VRNP97DEL", "ramR_disrupted",
        "rseA_K5Q", "rseA_N17K", "rseA_Q192K", "rseA_S127A",
    ],
    "Acinetobacter_baumannii": [
        # add Acinetobacter_baumannii colistin exclusions here
    ],
    # ---- add more organisms below ----
}

_DISRUPTION_SUFFIXES = ("_disrupted", "_absent", "_disruption")


def normalize_symbol(symbol: str) -> str:
    """
    Collapse the three equivalent suffix variants into a single canonical
    form (_disruption) so comparisons work regardless of which label was
    used.

        gene_disrupted  -> gene_disruption
        gene_absent     -> gene_disruption
        gene_disruption -> gene_disruption  (unchanged)
    """
    for suffix in ("_disrupted", "_absent"):
        if symbol.endswith(suffix):
            return symbol[: -len(suffix)] + "_disruption"
    return symbol


def parse_gene_list(organism: str) -> list[str]:
    """
    Return the deduplicated, ordered list of colistin-associated genes for
    the requested organism from GENE_LIST_DATA.
    """
    entries = GENE_LIST_DATA.get(organism.strip())
    if entries is None:
        available = ", ".join(sorted(GENE_LIST_DATA))
        sys.exit(
            f"[ERROR] Organism '{organism}' not found in the embedded gene list.\n"
            f"        Available: {available}"
        )

    seen: set[str] = set()
    genes: list[str] = []
    for gene in entries:
        gene = gene.strip()
        if gene and gene not in seen:
            seen.add(gene)
            genes.append(gene)
    return genes


def parse_exclude_list(organism: str) -> set[str]:
    """
    Build the colistin exclusion set from EXCLUSION_COLISTIN, filtered to
    *organism*. All three disruption suffix variants are normalised to
    _disruption.
    """
    entries = EXCLUSION_COLISTIN.get(organism.strip(), [])

    if not entries:
        print(
            f"[WARNING] No colistin exclusions defined for organism "
            f"'{organism}'; no exclusions applied."
        )

    return {normalize_symbol(str(e).strip()) for e in entries}


def list_organisms() -> None:
    """Print all unique organism names found in the embedded data and exit."""
    orgs_gene = set(GENE_LIST_DATA)
    orgs_excl = set(EXCLUSION_COLISTIN)
    all_orgs = sorted(orgs_gene | orgs_excl)

    print("\nAvailable organisms (colistin):")
    for org in all_orgs:
        in_gene = "gene_list" if org in orgs_gene else "          "
        in_excl = "exclude_list" if org in orgs_excl else ""
        print(f"  {org:<40}  {in_gene}  {in_excl}")
    sys.exit(0)
