from ..utils import (get_phenotypes_to_process,
                     pheno_has_interaction,
                     PheWebError,
                     get_phenocode_with_interaction,
                     get_phenocode_with_stratifications)
from .. import conf
from ..file_utils import (
    VariantFileWriter,
    write_json,
    get_generated_path,
    get_filepath,
    get_pheno_filepath,
    backup_file
)
from .read_input_file import PhenoReader
from .load_utils import parallelize_per_pheno, indent, get_phenos_subset

import itertools
import argparse
from typing import List, Dict, Any, Iterator
import uuid


def run(argv: List[str]) -> None:
    parser = argparse.ArgumentParser(
        description="import input files into a nice format"
    )
    parser.add_argument(
        "--phenos",
        help="Can be like '4,5,6,12' or '4-6,12' to run on only the phenos at those positions (0-indexed) in pheno-list.json (and only if they need to run)",
    )
    args = parser.parse_args(argv)

    phenos = get_phenos_subset(
        args.phenos) if args.phenos else get_phenotypes_to_process()

    # Single loop to handle both updates
    for pheno in phenos:
        if pheno_has_interaction(pheno):
            pheno["phenocode"] = get_phenocode_with_interaction(pheno)
        if conf.has_stratifications():
            pheno["phenocode"] = get_phenocode_with_stratifications(pheno)

    results_by_phenocode = parallelize_per_pheno(
        get_input_filepaths=get_input_filepaths,
        get_output_filepaths=get_output_filepaths,
        convert=convert,
        cmd="parse-input-files",
        phenos=phenos,
    )

    failed_results = {
        phenocode: value
        for phenocode, value in results_by_phenocode.items()
        if not value["succeeded"]
    }
    if failed_results:
        # failed_filepath = get_generated_path("tmp", f"parse-failures-{}.txt") #TODO: generate a unique filename for each slurm job?
        run_id = uuid.uuid4().hex[:8]
        failed_filepath = get_generated_path(
            "tmp", f"parse-failures-{run_id}.txt")
        print(f"Failed filepath: {failed_filepath}")

        write_json(
            filepath=failed_filepath + ".json",
            data=failed_results,
            indent=1,
            sort_keys=True,
        )
        write_failures(failed_filepath, failed_results)
        print(
            "\n{} phenotypes failed (saved to {!r})\n".format(
                len(failed_results), failed_filepath
            )
        )

        succeeded_phenos = [
            p for p in phenos if p["phenocode"] not in failed_results]
        succeeded_filepath = get_generated_path(
            "tmp", f"pheno-list-successful-only-{run_id}.json"
        )
        print(f"Succeeded-only filepath: {succeeded_filepath}")
        write_json(
            filepath=succeeded_filepath, data=succeeded_phenos, indent=1, sort_keys=True
        )
        if len(succeeded_phenos) == 0:
            raise PheWebError(
                "PheWeb was unable to parse the input files.  All {} phenotypes failed.\n\n".format(
                    len(phenos)
                )
                + "The errors for each phenotype are in {!r}\n".format(failed_filepath)
            )
        else:
            raise PheWebError(
                "Some files failed to parse.\n\n"
                + "A new pheno-list.json with only the {} phenotypes that succeeded (out of {} total) has been written to {!r}.\n".format(
                    len(succeeded_phenos), len(phenos), succeeded_filepath
                )
                + "To continue with only these phenotypes, run:\n"
                + "cp {!r} {!r}\n".format(
                    succeeded_filepath, get_filepath(
                        "phenolist", must_exist=False)
                )
                + "The errors for each failed phenotype are in {!r}\n".format(
                    failed_filepath
                )
            )


def get_input_filepaths(pheno: dict) -> List[str]:
    return pheno["assoc_files"]


def get_output_filepaths(pheno: dict) -> List[str]:
    return [get_pheno_filepath("parsed", pheno["phenocode"], must_exist=False)]


def write_failures(filepath: str, failed_results: Dict[str, Any]):
    with open(filepath, "w") as f:
        for phenocode, d in failed_results.items():
            f.write(
                "=== Error for phenocode {} ===\n{}\n\n".format(
                    phenocode, d["exception_tb"]
                )
            )


def convert(pheno: Dict[str, Any]) -> Iterator[Dict[str, Any]]:
    # suppress Exceptions so that we can report back on which phenotypes succeeded and which didn't.
    try:
        # if conf.stratified():
        #     pheno['phenocode'] = get_phenocode_with_stratifications(pheno)

        out_filepath = get_pheno_filepath(
            "parsed", pheno["phenocode"], must_exist=False)

        with VariantFileWriter(
            out_filepath
        ) as writer:

            backup_file(out_filepath, "parsed", "move")

            pheno_reader = PhenoReader(
                pheno, minimum_maf=conf.get_assoc_min_maf())
            variants = pheno_reader.get_variants()
            debugging_limit_num_variants = conf.get_debugging_limit_num_variants()
            if debugging_limit_num_variants:
                variants = itertools.islice(
                    variants, 0, debugging_limit_num_variants)
            writer.write_all(variants)

    except Exception as exc:
        import traceback

        yield {
            "type": "warning",  # TODO: make PerPhenoParallelizer print this.
            "warning_str": "Exception:\n"
            + indent(str(exc))
            + "\nTraceback:\n"
            + indent(traceback.format_exc())
            + "\nFiles:\n"
            + indent("\n".join(pheno["assoc_files"])),
        }
        yield {
            "succeeded": False,
            "exception_str": str(exc),
            "exception_tb": traceback.format_exc(),
        }
    else:
        yield {"succeeded": True}
