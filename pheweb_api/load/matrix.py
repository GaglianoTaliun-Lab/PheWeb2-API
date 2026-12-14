# TODO: Parallelize by chromosome.
#  Spawn a pheweb process to do each chromosome.  Each one must do:
#  + For every `pheno_gz/*.gz` and `sites/sites.tsv`, find the byte offset to the block that begins our chromosome.
#  + Now cffi down into a function just like our normal one, but which starts at that offset, discards variants until it hits the target chromosome, merges, and then exits.
#  + Don't append an empty block in `BgzipWriter:close()`.
#  When all the child processes are done, the main thread needs to concatenate all the single-chrom matrix files and then append an empty bgzip block to signal EOF.


from genericpath import exists

from ..utils import (
    get_phenolist_no_interaction,
    PheWebError,
    get_stratification_paths,
    get_phenocode_with_suffixes
)
from ..file_utils import MatrixReader, get_tmp_path, get_filepath, get_pheno_filepath, backup_file, get_matrix_subdir
from .load_utils import mtime, get_phenos_subset
from .cffi._x import ffi, lib
from .. import conf

import os
import glob
import pysam
import argparse
from typing import List
from ordered_set import OrderedSet


def should_run(matrix_gz_filepath) -> bool:
    sites_filepath = get_filepath("sites")

    if not os.path.exists(matrix_gz_filepath):
        return True

    # If the matrix's columns don't match the phenos in pheno-list, rebuild.

    if conf.has_stratifications():
        cur_phenocodes = OrderedSet(
            get_phenocode_with_suffixes(pheno)
            for pheno in get_phenolist_no_interaction()
        )
    else:
        cur_phenocodes = set(pheno["phenocode"]
                        for pheno in get_phenolist_no_interaction())


    if not conf.has_stratifications():
        try:
            matrix_phenocodes = set(MatrixReader().get_phenocodes())
        except Exception:
            return True  # if something broke, let's just rebuild the matrix.
        if matrix_phenocodes != cur_phenocodes:
            print("re-running because cur matrix has wrong phenos.")
            print(
                "- phenos in pheno-list.json but not matrix.tsv.gz:",
                ", ".join(repr(p) for p in cur_phenocodes - matrix_phenocodes),
            )
            print(
                "- phenos in matrix.tsv.gz but not pheno-list.json:",
                ", ".join(repr(p) for p in matrix_phenocodes - cur_phenocodes),
            )
            return True

    # If pheno_gz or sites.tsv are newer than matrix, rebuild.
    infilepaths = [
        get_pheno_filepath("pheno_gz", phenocode) for phenocode in cur_phenocodes
    ] + [sites_filepath]
    infile_modtime = max(mtime(filepath) for filepath in infilepaths)
    if infile_modtime > mtime(matrix_gz_filepath):
        print("rerunning because some input files are newer than matrix.tsv.gz")
        return True

    return False


def run(argv: List[str]) -> None:
    if "-h" in argv or "--help" in argv:
        print("Make a single large tabixed file of all phenotypes data")
        exit(1)

    parser = argparse.ArgumentParser(
        description="import input files into a nice format"
    )
    parser.add_argument(
        "--phenos",
        help="Can be like '4,5,6,12' or '4-6,12' to run on only the phenos at those positions (0-indexed) in pheno-list.json (and only if they need to run)",
    )
    args = parser.parse_args(argv)

    phenos = (
        get_phenos_subset(args.phenos)
        if args.phenos
        else get_phenolist_no_interaction()
    )
    if conf.has_stratifications():
        for stratification_path in set(get_stratification_paths(phenos)):
            matrix_gz_stratified_filepath = get_pheno_filepath(
                "matrix-stratified", stratification_path, must_exist=False
            )
            run_matrix_functions(
                matrix_gz_stratified_filepath, stratification_path)
    else:
        matrix_gz_filepath = get_filepath("matrix", must_exist=False)
        run_matrix_functions(matrix_gz_filepath)


def create_matrix(
    sites_filepath, pheno_gz_glob, matrix_gz_tmp_filepath, matrix_gz_filepath
):
    # we don't need `ffi.new('char[]', ...)` because args are `const`
    ret = lib.cffi_make_matrix(
        sites_filepath.encode("utf8"),
        pheno_gz_glob.encode("utf8"),
        matrix_gz_tmp_filepath.encode("utf8"),
    )

    ret_bytes = ffi.string(ret, maxlen=1000)
    if ret_bytes != b"ok":
        raise PheWebError(
            "The portion of `pheweb matrix` written in c++/cffi failed with the message "
            + repr(ret_bytes)
        )

    os.replace(matrix_gz_tmp_filepath, matrix_gz_filepath)


def append_to_matrix(
        sites_filepath, phenos_to_process, matrix_gz_tmp_filepath, matrix_gz_filepath
):

    pheno_files = [
        get_pheno_filepath("pheno_gz", phenocode).encode("utf8")
        for phenocode in phenos_to_process
    ]

    pheno_files_c = [ffi.new("char[]", path) for path in pheno_files]

    c_files = ffi.new("char*[]", pheno_files_c)

    ret = lib.cffi_append_to_matrix(
        sites_filepath.encode("utf8"),
        c_files,
        len(pheno_files),
        matrix_gz_filepath.encode("utf8"),
        matrix_gz_tmp_filepath.encode("utf8"),
    )

    ret_bytes = ffi.string(ret, maxlen=1000)
    if ret_bytes != b"ok":
        raise PheWebError(
            "The portion of `pheweb matrix` written in c++/cffi failed with the message "
            + repr(ret_bytes)
        )

    pysam.tabix_index(
        filename=matrix_gz_tmp_filepath,
        force=True,
        seq_col=0,
        start_col=1,
        end_col=1,  # note: column indexes start at 0, whereas `/usr/bin/tabix` starts at 1
    )

    backup_file(matrix_gz_filepath, get_matrix_subdir(), "move")

    os.replace(matrix_gz_tmp_filepath, matrix_gz_filepath)


def create_matrix_tbi(matrix_gz_filepath):
    matrix_tbi_filepath = matrix_gz_filepath + ".tbi"
    if not os.path.exists(matrix_tbi_filepath) or mtime(matrix_tbi_filepath) < mtime(
        matrix_gz_filepath
    ):
        tmp_tbi = get_tmp_path(matrix_tbi_filepath)
        try:
            print("tabixing matrix")

            if os.path.exists(matrix_tbi_filepath):
                os.replace(matrix_tbi_filepath, tmp_tbi)

            backup_file(matrix_tbi_filepath, get_matrix_subdir(), "move")

            pysam.tabix_index(
                filename=matrix_gz_filepath,
                force=True,
                seq_col=0,
                start_col=1,
                end_col=1,
            )

        except Exception as e:
            if os.path.exists(tmp_tbi):
                os.replace(tmp_tbi, matrix_tbi_filepath)

        backup_file(tmp_tbi, get_matrix_subdir(), "move")

    else:
        print(f"{matrix_tbi_filepath} is up-to-date!")


def run_matrix_functions(
    matrix_gz_filepath: str,
    stratification: str = "",
) -> None:

    sites_filepath = get_filepath("sites")
    matrix_gz_tmp_filepath = get_tmp_path(matrix_gz_filepath)

    # Appending to matrix if matrix already exists
    if os.path.exists(matrix_gz_filepath):

        phenos_already_in_matrix = list(
            set(MatrixReader(matrix_gz_filepath).get_phenocodes()))

        phenolist_phenocodes = set(pheno["phenocode"]
                                   for pheno in get_phenolist_no_interaction())

        if conf.has_stratifications():
            phenolist_phenocodes = OrderedSet(
                get_phenocode_with_suffixes(pheno)
                for pheno in get_phenolist_no_interaction()
            )

            # Keep pheno from current stratification not in matrix
            phenos_to_process = [
                pheno for pheno in phenolist_phenocodes
                if pheno not in phenos_already_in_matrix and
                stratification in pheno  # Might not be needed
            ]

        else:
            phenos_to_process = [
                pheno for pheno in phenolist_phenocodes
                if pheno not in phenos_already_in_matrix
            ]

        if phenos_to_process:
            print(
                f"appending {len(phenos_to_process)} news phenotypes to {matrix_gz_filepath}.")

            append_to_matrix(
                sites_filepath, phenos_to_process, matrix_gz_tmp_filepath, matrix_gz_filepath
            )

        else:
            print(f"{matrix_gz_filepath} is up-to-date!")
    # Writing matrix file from scratch
    else:
        print(f"Creating {matrix_gz_filepath}.")

        pheno_gz_glob = get_filepath(
            "pheno_gz") + "/*" + stratification + "*.gz"
        create_matrix(
            sites_filepath, pheno_gz_glob, matrix_gz_tmp_filepath, matrix_gz_filepath
        )

    create_matrix_tbi(matrix_gz_filepath)
