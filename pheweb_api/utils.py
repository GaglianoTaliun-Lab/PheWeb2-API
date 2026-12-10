import math
import importlib.util
import json
import os
import csv
import boltons.mathutils
import urllib.parse
import types
import typing as ty
from typing import Dict


class PheWebError(Exception):
    """implies that an exception is being handled by PheWeb, so its message should just be printed."""


def load_module_from_filepath(module_name: str, filepath: str) -> types.ModuleType:
    spec = importlib.util.spec_from_file_location(module_name, filepath)
    if not spec:
        raise Exception(module_name, filepath, spec)
    module = importlib.util.module_from_spec(spec)
    module.__spec__.loader.exec_module(module)  # type: ignore
    return module


def round_sig(x: float, digits: int) -> float:
    """
    Rounding to n significant digits.
    """
    if x == 0:
        return 0
    elif abs(x) == math.inf or math.isnan(x):
        raise ValueError("Cannot round infinity or NaN")
    else:
        log = math.log10(abs(x))
        digits_above_zero = int(math.floor(log))
        return round(x, digits - 1 - digits_above_zero)


def approx_equal(a: float, b: float, tolerance: float = 1e-4) -> bool:
    """
    Computing if a and b approximativaly equals based on a tolerance factor.
    """
    return abs(a - b) <= max(abs(a), abs(b)) * tolerance


def fmt_seconds(seconds: float) -> str:
    """
    Converting float seconds into seconds, minutes or hours as an str
    """
    if seconds < 5 * 60:
        return "{} seconds".format(int(seconds))
    if seconds < 5 * 60 * 60:
        return "{} minutes".format(int(seconds // 60))
    return "{} hours".format(int(seconds // 60 // 60))


def get_phenolist(filepath: ty.Optional[str] = None) -> ty.List[ty.Dict[str, ty.Any]]:
    # TODO: should this be memoized?
    from .file_utils import get_filepath

    # Allow override for unit testing
    filepath = filepath or get_filepath("phenolist")
    try:
        with open(os.path.join(filepath)) as f:
            phenolist = json.load(f)
    except (FileNotFoundError, PermissionError):
        raise PheWebError(
            "You need a file to define your phenotypes at '{}'.\n".format(
                filepath)
            + "For more information on how to make one, see <https://github.com/statgen/pheweb#3-make-a-list-of-your-phenotypes>"
        )
    except json.JSONDecodeError as exc:
        raise PheWebError(
            "Your file at '{}' contains invalid json.\n".format(filepath)
        ) from exc
    for pheno in phenolist:
        pheno["phenocode"] = urllib.parse.quote_plus(pheno["phenocode"])
    return phenolist


def get_phenolist_no_interaction(filepath: ty.Optional[str] = None) -> ty.List[ty.Dict]:
    # TODO: should this be memoized?
    from .file_utils import get_filepath

    # Allow override for unit testing
    filepath = filepath or get_filepath("phenolist")
    try:
        with open(os.path.join(filepath)) as f:
            phenolist = json.load(f)
    except (FileNotFoundError, PermissionError):
        raise PheWebError(
            "You need a file to define your phenotypes at '{}'.\n".format(
                filepath)
            + "For more information on how to make one, see <https://github.com/statgen/pheweb#3-make-a-list-of-your-phenotypes>"
        )
    except json.JSONDecodeError as exc:
        raise PheWebError(
            "Your file at '{}' contains invalid json.\n".format(filepath)
        ) from exc

    i = 0
    while i < len(phenolist):
        if pheno_has_interaction(phenolist[i]):
            del phenolist[i]  # Remove the element from the list
        else:
            phenolist[i]["phenocode"] = urllib.parse.quote_plus(
                phenolist[i]["phenocode"]
            )
            i += 1  # Move to the next element only if not deleted
    return phenolist


def get_phenotype_summary(
    filepath: ty.Optional[str] = None,
) -> ty.List[ty.Dict[str, ty.Any]]:
    from .file_utils import get_filepath

    filepath = filepath or get_filepath("phenotypes_summary", must_exist=False)

    if not os.path.exists(filepath):
        return []

    try:
        with open(os.path.join(filepath)) as f:
            phenotype_summary = json.load(f)
    except (FileNotFoundError, PermissionError):
        raise PheWebError(
            "You need a file to define your phenotypes summary at '{}'.\n".format(
                filepath
            )
        )
    except json.JSONDecodeError as exc:
        raise PheWebError(
            "Your file at '{}' contains invalid json.\n".format(filepath)
        ) from exc
        for pheno in phenotype_summary:
            pheno["phenocode"] = urllib.parse.quote_plus(pheno["phenocode"])
    return phenotype_summary


def get_phenotypes_to_process() -> ty.List[ty.Dict[str, ty.Any]]:
    """
    Return phenotypes to process based on phenolist file.
    Discounting any phenotypes already processed from summary.
    """

    phenos_to_process = get_phenolist()

    summary = get_phenotype_summary()

    summary_phenocodes = [get_phenocode_with_suffixes(
        pheno) for pheno in summary]

    phenos_to_process = [pheno for pheno in phenos_to_process
                         if get_phenocode_with_suffixes(pheno) not in summary_phenocodes]

    return phenos_to_process


def pad_gene(start: int, end: int) -> ty.Tuple[int, int]:
    """
    Calculates a range to show in LocusZoom region views for a gene.
    Adds 100kb on each side, but never go below 0 or pad longer than 500kb (LocusZoom's max_region_scale).
    """
    total_padding = boltons.mathutils.clamp(
        int(500e3) - (end - start), 0, int(200e3))
    padding_on_left = min(
        total_padding // 2, start
    )  # if start < padding//2, use `start` to avoid going below 0.
    padding_on_right = min(
        int(100e3), total_padding - padding_on_left
    )  # put the remaining padding on the right, but not more than 100kb.
    return (start - padding_on_left, end + padding_on_right)


chrom_order_list = [str(i) for i in range(1, 22 + 1)] + ["X", "Y", "MT"]
chrom_order = {chrom: index for index, chrom in enumerate(chrom_order_list)}
chrom_aliases = {"23": "X", "24": "Y", "25": "MT", "M": "MT"}
for chrom in chrom_order_list:
    chrom_aliases["chr{}".format(chrom)] = chrom
for alias, chrom in list(chrom_aliases.items()):
    chrom_aliases["chr{}".format(alias)] = chrom


def get_gene_tuples_with_ensg() -> ty.Iterator[ty.Tuple[str, int, int, str, str]]:
    from .file_utils import get_filepath

    with open(get_filepath("genes")) as f:
        for row in csv.reader(f, delimiter="\t"):
            assert row[0] in chrom_order, row[0]
            yield (row[0], int(row[1]), int(row[2]), row[3], row[4])


def get_gene_tuples() -> ty.Iterator[ty.Tuple[str, int, int, str]]:
    for chrom, start, end, genename, ensg in get_gene_tuples_with_ensg():
        yield (chrom, start, end, genename)


def get_padded_gene_tuples() -> ty.Iterator[ty.Tuple[str, int, int, str, int, int]]:
    for chrom, start, end, genename, ensg in get_gene_tuples_with_ensg():
        # HX: here we want to keep the true range of a gene for further calculation
        #     true range at the end to make sure they are not used for checking range
        true_start, true_end = start, end
        start, end = pad_gene(start, end)
        yield (chrom, start, end, genename, true_start, true_end)


def get_phenocode_with_interaction(pheno: dict) -> str:
    phenocode = pheno["phenocode"]
    if pheno_has_interaction(pheno):
        phenocode += ".interaction-" + pheno["interaction"]

    return phenocode

def get_phenocode_with_stratifications(pheno: dict) -> str:

    phenocode = pheno["phenocode"]

    if pheno_has_stratification(pheno):

        for stratification in pheno["stratification"]:
            phenocode += "." + pheno["stratification"][stratification]

    return phenocode


def get_phenocode_with_suffixes(pheno: dict) -> str:
    from .conf import has_stratifications
    phenocode = pheno["phenocode"]
    if pheno_has_interaction(pheno):
        phenocode += ".interaction-" + pheno["interaction"]
    if has_stratifications() and pheno_has_stratification(pheno):
        for stratification in pheno["stratification"]:
            phenocode += "." + pheno["stratification"][stratification]
    return phenocode

def pheno_has_interaction(pheno: dict) -> bool:

    if "interaction" not in pheno or not pheno["interaction"]:
            return False

    return True
    

def pheno_has_stratification(pheno: dict) -> bool:

    if "stratification" not in pheno or not pheno["stratification"]:
        return False

    return True

def get_stratification_paths_server(phenos: dict) -> [str]:
    stratification_paths = []
    for pheno in phenos:
        stratification_path = ""
        for stratification in phenos[pheno]["stratification"]:
            stratification_path += "." + \
                phenos[pheno]["stratification"][stratification]
        stratification_paths.append(stratification_path)
    return stratification_paths


def get_stratification_paths(phenos: dict) -> [str]:
    stratification_paths = []
    for pheno in phenos:
        stratification_path = ""
        for stratification in pheno["stratification"]:
            stratification_path += "." + \
                pheno["stratification"][stratification]
        stratification_paths.append(stratification_path)
    return list(set(stratification_paths))


def get_stratifications(phenos: list) -> ty.Dict[str, ty.Any]:
    stratification_list = []
    for pheno in phenos:
        pheno["phenocode"] = urllib.parse.quote_plus(pheno["phenocode"])
        stratification_list.append(pheno["stratification"])

    unique_values = {}
    for item in stratification_list:
        for key, value in item.items():
            if key not in unique_values:
                unique_values[key] = set()
            unique_values[key].add(value)

    return unique_values


# From <https://m.ensembl.org/info/genome/variation/prediction/predicted_data.html>
_lof_csqs = [
    "transcript_ablation",
    "frameshift_variant",
    "stop_gained",
    "stop_lost",
    "start_lost",
    "splice_acceptor_variant",
    "splice_donor_variant",
    "transcript_amplification",
]
_nonsyn_csqs = [
    "inframe_insertion",
    "inframe_deletion",
    "missense_variant",
    "protein_altering_variant",
]
vep_consqeuence_category: Dict[str, str] = {}
for csq in _lof_csqs:
    vep_consqeuence_category[csq] = "lof"
for csq in _nonsyn_csqs:
    vep_consqeuence_category[csq] = "nonsyn"
