from ...utils import PheWebError, pheno_has_interaction
from ...file_utils import (
    make_basedir,
    get_filepath,
    read_maybe_gzip,
    backup_file
)
from ..read_input_file import PhenoReader
from ...conf import has_stratifications

import os
import string
import json
import csv
import glob
import re
import itertools
import sys
import copy
import boltons.iterutils
import tqdm
import datetime
import shutil


def get_phenolist_with_globs(globs, star_is_phenocode):
    phenolist = []
    with tqdm.tqdm(total=int(1e100), bar_format="Found {n:7} files") as progressbar:
        for g in globs:
            g = os.path.expanduser(g)
            num_files_in_this_glob = 0
            for filepath in glob.iglob(g):
                num_files_in_this_glob += 1
                phenolist.append({"assoc_files": [os.path.abspath(filepath)]})
                if star_is_phenocode:
                    phenolist[-1]["phenocode"] = _extract_star(g, filepath)
                progressbar.update()
            if num_files_in_this_glob == 0:
                progressbar.write(
                    "\rWARNING: the shell-glob {!r} didn't match any files\n".format(
                        g)
                )
    print("NOTE: found {} association files".format(len(phenolist)))
    return phenolist


def _extract_star(glob_pattern, filepath):
    if "*" not in glob_pattern:
        raise PheWebError(
            "You tried to use --star-is-phenocode, but your pattern {!r} doesn't contain any *s.  If you tried to use a *, maybe wrap your pattern in single-quotes (') to prevent your shell from expanding it."
        )
    regex = "^{}$".format(re.escape(glob_pattern).replace(r"\*", "([^/]*)"))
    matches = re.match(regex, filepath).groups()
    if boltons.iterutils.same(matches):
        return matches[0]
    raise PheWebError(
        "You used --star-is-phenocode with the pattern {!r} which found the file {!r}, but the *s appeared to match {!r}, which are different.".format(
            glob, filepath, matches
        )
    )


assert _extract_star("/foo/pheno-*.epacts.gz",
                     "/foo/pheno-bar.epacts.gz") == "bar"
assert (
    _extract_star("/foo/*/pheno-*.epacts.gz",
                  "/foo/bar/pheno-bar.epacts.gz") == "bar"
)


def extract_phenocode_from_filepath(phenolist, regex):
    print("NOTE: working with {} phenos".format(len(phenolist)))
    re_pattern_type = (
        re._pattern_type if hasattr(re, "_pattern_type") else re.Pattern
    )  # changed in py3.7
    if not isinstance(regex, re_pattern_type):
        regex = re.compile(regex)
    for pheno in phenolist:
        if "assoc_files" not in pheno:
            raise PheWebError(
                "ERROR: At least one phenotype doesn't have the key 'assoc_files'."
            )
        if not pheno["assoc_files"]:
            raise PheWebError(
                "ERROR: At least one phenotype has an empty 'assoc_files' list."
            )
        phenocodes = []
        for assoc_filepath in pheno["assoc_files"]:
            match = re.search(regex, assoc_filepath)
            if match is None:
                raise PheWebError(
                    "ERROR: The regex {!r} doesn't match the filepath {!r}".format(
                        regex.pattern, assoc_filepath
                    )
                )
            groups = match.groups()
            if len(groups) != 1:
                raise PheWebError(
                    "ERROR: The regex {!r} doesn't capture any groups on the filepath {!r}!  You're using parentheses without backslashes, right?".format(
                        regex.pattern, assoc_filepath
                    )
                )
            phenocodes.append(groups[0])
        if len(set(phenocodes)) != 1:
            raise PheWebError(
                "ERROR: At least one phenotype gets multiple different phenocodes from its several association filepaths.  Here they are: {!r}".format(
                    list(set(phenocodes))
                )
            )
        if "phenocode" in pheno:
            if pheno["phenocode"] != phenocodes[0]:
                raise PheWebError(
                    """\
ERROR: The regex {!r} matched the filepaths {!r} to produce the phenocode {!r}.  But that phenotype already had a phenocode, {!r}.
""".format(regex.pattern, pheno["assoc_files"], phenocodes[0], pheno["phenocode"])
                )
        pheno["phenocode"] = phenocodes[0]
    return phenolist


def check_that_columns_are_present(phenolist, columns):
    error_message = ""
    for col in columns:
        phenos_without_col = [pheno for pheno in phenolist if col not in pheno]
        if phenos_without_col:
            error_message += (
                "ERROR: the column {!r} is required but {} phenotypes don't have it.\n".format(
                    col, len(phenos_without_col)
                )
                + "Here are a few phenotypes that are missing that column:\n"
            )
            for pheno in phenos_without_col[:3]:
                error_message += "- {}\n".format(pheno)
            error_message += "\n"
    if error_message:
        raise PheWebError(error_message)


def check_that_phenocode_is_unique(phenolist):
    # if stratified is True, then verify that the same stratifications are not present for the non-unique phenocode

    # also check for interaction
    if has_stratifications():
        phenocodes_stratifications = [
            [pheno["phenocode"], pheno["stratification"]]
            for pheno in phenolist
            if not pheno_has_interaction(pheno)
        ]
        seen = []
        duplicates = []
        for stratification in phenocodes_stratifications:
            if stratification in seen:
                duplicates.append(stratification)
            else:
                seen.append(stratification)

        # Print the duplicates (if any)
        if duplicates:
            raise PheWebError(
                "ERROR: At least one phenocode + stratification combination is used multiple times.\n"
                + "Here are some repeated phenocodes: {!r}\n".format(duplicates[:5])
            )

    else:
        phenocodes = [pheno["phenocode"] for pheno in phenolist]
        phenocode_groups = boltons.iterutils.bucketize(
            phenocodes, key=lambda p: p
        ).values()
        repeated_phenocodes = [
            phenocode_group
            for phenocode_group in phenocode_groups
            if len(phenocode_group) > 1
        ]
        if repeated_phenocodes:
            raise PheWebError(
                "ERROR: At least one phenocode is used by multiple phenotypes.\n"
                + "Here are some repeated phenocodes: {!r}\n".format(
                    repeated_phenocodes[:5]
                )
            )


def check_that_all_phenos_have_same_columns(phenolist):
    all_columns = list(
        boltons.iterutils.unique(col for pheno in phenolist for col in pheno)
    )
    for pheno in phenolist:
        for col in all_columns:
            if col not in pheno:
                raise PheWebError(
                    "ERROR: the column {!r} is in at least one phenotype but not in {!r}".format(
                        col, pheno
                    )
                )


def check_that_all_phenotypes_have_assoc_files(phenolist):
    for pheno in phenolist:
        if "assoc_files" not in pheno:
            raise PheWebError(
                "Some phenotypes don't have any association files")
        if not isinstance(pheno["assoc_files"], list):
            raise PheWebError(
                "Assoc_files is not a list for some phenotypes.  I don't know how that happened but it's bad."
            )
        if any(not isinstance(s, str) for s in pheno["assoc_files"]):
            raise PheWebError(
                "assoc_files contains things other than strings for some phenotypes."
            )


def check_that_num_samples_controls_cases_agree(phenolist):
    for pheno in phenolist:
        if all(key in pheno for key in ["num_samples", "num_cases", "num_controls"]):
            if pheno["num_cases"] != "" and pheno["num_controls"] != "":
                total_samples = int(pheno["num_cases"]) + \
                    int(pheno["num_controls"])
                if int(pheno["num_samples"]) != total_samples:
                    raise PheWebError(
                        "The pheno {} has num_samples={} but num_cases+num_controls={}: {}".format(
                            pheno["phenocode"],
                            pheno["num_samples"],
                            total_samples,
                            pheno,
                        )
                    )


def extract_info_from_assoc_files(phenolist):
    for pheno in tqdm.tqdm(phenolist, bar_format="Read {n:7} files"):
        pheno.update(PhenoReader(pheno).get_info())
    return phenolist


def filter_phenolist(phenolist, filter_func, name_for_debugging=""):
    passing_phenos = []
    failing_phenos = []
    for pheno in phenolist:
        if filter_func(pheno):
            passing_phenos.append(pheno)
        else:
            failing_phenos.append(pheno)
    print(
        "running filter {}: {} phenos pass, {} phenos fail.".format(
            name_for_debugging, len(passing_phenos), len(failing_phenos)
        )
    )
    if failing_phenos:
        print("Here's the first phenotype that failed:",
              json.dumps(failing_phenos[0]))
    return passing_phenos


def hide_small_numbers_of_samples(phenolist, minimum_visible_number=50):
    # Hide small numbers of cases for identifiability reasons.
    for pheno in phenolist:
        for key in ["num_cases", "num_controls", "num_samples"]:
            if key in pheno and pheno[key] < minimum_visible_number:
                pheno[key] = "<{}".format(minimum_visible_number)
    return phenolist

def import_phenolist(filepath, import_func, required_fields):
    """
    Return a list-of-dicts with the original column names, or integers if none.
    """

    # NOTE: It'd be great to use pandas for this.
    if not os.path.exists(filepath):
        raise PheWebError(
            "ERROR: unable to import {!r} because it doesn't exist".format(
                filepath)
        )
    with read_maybe_gzip(filepath) as f:
        try:
            return json.load(f)
        except ValueError:
            if filepath.endswith(".json"):
                raise PheWebError(
                    "The filepath {!r} ends with '.json' but reading it as json failed.".format(
                        filepath
                    )
                )
        # Try csv.reader() with csv.Sniffer().sniff()
        f.seek(0)
        phenos = import_func(f, required_fields)
        if phenos is not None:
            return phenos
        raise PheWebError(
            "I couldn't figure out how to open the file {!r}, sorry.".format(
                filepath)
        )


def _import_phenolist_csv(f, required_fields) -> list[dict]:
    """
    Import phenolist csv and returns list of pheno ready to be jsonified.
    Forcing required fields to exists.
    """

    # Note: If a csv (1) contains commas in quoted cells and (2) doesn't have any line that starts with a quoted cell,
    #       then sometimes this makes very bad choices.
    #       In particular, if all lines have the same number of some other character (even a letter), that character might become the delimeter.
    try:
        dialect = csv.Sniffer().sniff(f.read(4096))
    except Exception as exc:
        raise PheWebError(
            "Sniffing csv format failed.  Check that your csv file is well-formed.  If it is, try delimiting with tabs or semicolons."
        ) from exc
    if dialect.delimiter in string.ascii_letters or dialect.delimiter in string.digits:
        raise PheWebError(
            "Our csv sniffer decided that {!r} looks like the most likely delimiter in your csv file, but that's crazy.".format(
                dialect.delimiter
            )
        )

    # Extracting header
    f.seek(0)
    try:
        rows = list(csv.reader(f, dialect))
    except ValueError:
        return None
    num_cols = len(rows[0])

    fieldnames, rows = rows[0], rows[1:]

    # Any empty fieldnames?
    if any(fieldname is None or fieldname == "" for fieldname in fieldnames):
        raise PheWebError("bad csv header")

    # Columns names are uniques
    assert len(set(fieldnames)) == len(fieldnames)

    # Ensuring manifest file have required fields
    if any([field not in fieldnames for field in required_fields]):
        raise PheWebError(f"Csv manifest file does not contains one of the following columns: {", ".join(required_fields)}")

    # Adding stratification fields

    phenocode_colnum = fieldnames.index("phenocode")

    stratification_colnumbers = [
        i
        for i in range(0, len(fieldnames))
        if fieldnames[i].startswith("stratification.")
    ]
    stratifications = [
        fieldname
        for fieldname in fieldnames
        if fieldname.startswith("stratification.")
    ]

    if has_stratifications():
        if not stratifications:
            raise PheWebError("ENABLE_STRATIFICATIONS is set to True in `config.py` — your manifest file should contains stratifications columns")
    else:
        # Phenocode should be unique
        
        seen = []
        duplicated = []
        for row in rows:
            phenocode = row[phenocode_colnum]
            if phenocode in seen:
                duplicated.append(phenocode)
            else:
                seen.append(phenocode)
        if duplicated:
            raise PheWebError(
                            "ERROR: At least one phenocode is used by multiple phenotypes.\n"
                            + "Here are some repeated phenocodes: {!r}\n".format(
                                duplicated[:5]
                            )
                        )

        # There should be no stratifications
        if stratifications:
            raise PheWebError("ENABLE_STRATIFICATIONS is set to False in `config.py` — your manifest file should not contains stratifications columns")

    # Listing stratification for every phenotypes
    stratification_list = []

    if stratifications:
        for row in rows:

            # Adding stratification even if empty
            stratification_dict = {}

            for i, stratification in enumerate(stratifications):

                # If phenotype has give stratification, add it
                if row[stratification_colnumbers[i]]:
                    stratification_dict[stratification.removeprefix("stratification.")] = (
                        row[stratification_colnumbers[i]]
                    )

            stratification_list.append(stratification_dict)

    # Checking if any required field is missing for any phenotype

    failing_phenotypes = {}

    required_fields_idx = [i for i in range(
        len(fieldnames)) if fieldnames[i] in required_fields]

    for row in rows:
        missing_fields = []
        for f in required_fields_idx:
            if not row[f]:
                missing_fields.append(fieldnames[f])

        if missing_fields:
            idx = row[phenocode_colnum] + "." + ".".join(row[i] for i in stratification_colnumbers)
            failing_phenotypes[idx] = ", ".join(missing_fields)

    # If so, raising error and printing missing pheno/values
    if failing_phenotypes:
        phenocode_idx = fieldnames.index("phenocode")
        error_msg = []
        for pheno, missing_fields in failing_phenotypes.items():
            phenocode = pheno[phenocode_idx]
            stratifications = "_".join(
                strat for s, strat in enumerate(stratifications) if pheno[s])
            error_msg.append(
                f"{phenocode} {stratifications}: {missing_fields}")
        error_msg = "\n".join(error_msg)
        raise PheWebError(
            f"Error ingesting manifest file, some phenotypes are missing value(s) for required fields: \n{error_msg}")

    # Extracting every phenotype and adding to list
    # Every phenotype is a dictionnary
    phenolist = []

    for index, row in enumerate(rows):
        json_object = {}
        for i in range(num_cols):

            if not fieldnames[i].startswith("stratification."):
                json_object[fieldnames[i]] = row[i]
        if stratification_list:
            json_object["stratification"] = stratification_list[index]
        phenolist.append(json_object)

    return phenolist


def interpret_json(phenolist):
    for pheno in phenolist:
        for k in pheno:
            if isinstance(pheno[k], str) and pheno[k].startswith("json:"):
                s = pheno[k][len("json:"):]
                try:
                    pheno[k] = json.loads(s)
                except Exception as exc:
                    raise PheWebError(
                        "The input file contained an invalid field marked to be interpreted as json: {!r}".format(
                            pheno[k]
                        )
                    ) from exc
    return phenolist


def split_values_on_pipes(phenolist):
    all_keys = list(set(itertools.chain.from_iterable(phenolist)))
    str_keys = [
        key
        for key in all_keys
        if all(isinstance(pheno.get(key, None), str) for pheno in phenolist)
    ]
    pipe_keys = [
        key for key in str_keys if any("|" in pheno.get(key, "") for pheno in phenolist)
    ]
    if pipe_keys:
        print(
            "Here are the keys that are going to be split into lists (ie, all values are strings and at least one contains '|'):"
        )
        for key in pipe_keys:
            print("- {!r}".format(key))
        for key in pipe_keys:
            for pheno in phenolist:
                if key in pheno:
                    pheno[key] = pheno[key].split("|")
    return phenolist


def listify_assoc_files(phenolist):
    for pheno in phenolist:
        if "assoc_files" in pheno and not isinstance(pheno["assoc_files"], list):
            if not isinstance(pheno["assoc_files"], str):
                raise PheWebError(
                    "assoc_files is of unsupported type({!r}). value: {!r}".format(
                        type(pheno["assoc_files"]), pheno["assoc_files"]
                    )
                )
            pheno["assoc_files"] = [pheno["assoc_files"]]
    return phenolist

# convert "null" string in interaction to actual null


def split_phenos_on_interaction(phenolist):
    all_keys = list(set(itertools.chain.from_iterable(phenolist)))

    # check if interaction is present
    if "interaction" not in all_keys:
        return phenolist

    for pheno in phenolist:
        if pheno["interaction"] == "null" or pheno["interaction"] == "":
            pheno["interaction"] = None

    return phenolist


def numify_numeric_cols(phenolist):
    int_regex = re.compile(r"^-?\d+$")  # Matches integers (e.g., -1, 0, 42)

    def is_int(value):
        """Check if a value is an integer-like string."""
        return isinstance(value, str) and int_regex.fullmatch(value)

    for pheno in phenolist:
        for key, value in pheno.items():
            if is_int(value):
                pheno[key] = int(value)

    return phenolist


def boolify_boolean_cols(phenolist):
    def is_bool_string(value):
        return isinstance(value, str) and value.strip().lower() in {"true", "false"}

    # Loop over each dictionary in the phenolist and its keys
    for pheno in phenolist:
        for key, value in pheno.items():
            if is_bool_string(value):
                pheno[key] = value.strip().lower(
                ) == "true"  # Convert to boolean

    return phenolist


def import_phenolist_post(phenolist, delimit_lists_with_pipe):
    phenolist = interpret_json(phenolist)
    if delimit_lists_with_pipe:
        phenolist = split_values_on_pipes(phenolist)
    phenolist = split_phenos_on_interaction(phenolist)
    phenolist = listify_assoc_files(phenolist)
    phenolist = numify_numeric_cols(phenolist)
    phenolist = boolify_boolean_cols(phenolist)
    return phenolist


def print_as_csv(phenolist):
    phenolist = copy.deepcopy(phenolist)
    all_columns = sorted(set(col for pheno in phenolist for col in pheno))
    w = csv.DictWriter(sys.stdout, all_columns)
    w.writeheader()
    for pheno in phenolist:
        for k in pheno:
            if isinstance(pheno[k], (int, float)):
                pass
            elif isinstance(pheno[k], str):
                pass
            elif (
                isinstance(pheno[k], list)
                and len(pheno[k]) > 0
                and all(isinstance(v, str) for v in pheno[k])
                and all("|" not in v for v in pheno[k])
            ):
                pheno[k] = "|".join(pheno[k])
            else:
                pheno[k] = "json:" + json.dumps(pheno[k])
        w.writerow(pheno)


def rename_column(phenolist, old_name, new_name):
    for pheno in phenolist:
        if new_name in pheno:
            raise PheWebError(
                "ERROR: You're renaming the column {!r} to {!r}, but {!r} already exists in the phenotype {!r}.".format(
                    old_name, new_name, new_name, pheno
                )
            )
        if old_name not in pheno:
            raise PheWebError(
                "ERROR: You're renaming the column {!r} to {!r}, but {!r} doesn't exist in the phenotype {!r}.".format(
                    old_name, new_name, old_name, pheno
                )
            )
        pheno[new_name] = pheno[old_name]
        del pheno[old_name]
    return phenolist


def keep_only_columns(phenolist, good_keys):
    for pheno in phenolist:
        for key in list(pheno):
            if key not in good_keys:
                del pheno[key]
    return phenolist


class _hashabledict(dict):
    # TODO: could this be recursive? at that point, just jsonify everything.
    def __key(self):
        return tuple((k, self[k]) for k in sorted(self))

    def __hash__(self):
        return hash(self.__key())

    def __eq__(self, other):
        return self.__key() == other.__key()


def _get_hashable(obj):
    if isinstance(obj, dict):
        return _hashabledict(obj)
    assert hasattr(obj, "__hash__")
    return obj


def get_phenoc_strat_interaction(p):
    """
    Return frozenset of informations about a phenotype that makes it
    unique (phenocode, stratifications, interaction).
    Values order is irrelevent.
    """
    return frozenset([p["phenocode"]] +
                     [v for v in list(p["stratification"].values())] +
                     [str(p["interaction"])])


def append_pheno_list(old_pheno_list, new_phenolist):
    """
    Replace entries in old_pheno_list with those from new_phenolist
    when (phenocode, stratification) match, and append new ones.
    """

    existing_phenos = [
        get_phenoc_strat_interaction(p)
        for p in old_pheno_list
    ]

    new_phenos = [
        get_phenoc_strat_interaction(p)
        for p in new_phenolist
    ]

    pheno_intersection = set(existing_phenos).intersection(new_phenos)

    if len(pheno_intersection) > 0:
        str_pheno_intersection = "\n".join(
            [" ".join(p) for p in pheno_intersection])
        raise PheWebError(
            f"New pheno-list contains phenotypes already existing in current pheno-list:\n{str_pheno_intersection}"
        )

    return old_pheno_list + new_phenolist


def sort_by_phenocode(phenolist):
    return sorted(phenolist, key=lambda pheno: pheno.get("phenocode", ""))


def merge_in_info(phenolist, more_info_rows, allow_missing_fields=False):
    "This function assumes that every pheno in phenolist has exactly one match (ie, same phenocode) in more_info_rows"
    # TODO: rename "more_info_rows" something else.
    for t in [phenolist, more_info_rows]:
        # check_that_all_phenos_have_same_columns(t)
        check_that_phenocode_is_unique(t)
        check_that_columns_are_present(t, ["phenocode"])
    keys_to_add = set(itertools.chain.from_iterable(more_info_rows)) - set(
        itertools.chain.from_iterable(phenolist)
    )
    print("new columns being added to pheno-list: {!r}".format(keys_to_add))
    more_info_by_phenocode = {row["phenocode"]: row for row in more_info_rows}
    for pheno in phenolist:
        row = more_info_by_phenocode.get(pheno["phenocode"], None)
        if row is None:
            raise PheWebError(
                "ERROR: there's no row in your info-to-merge file with the phenocode {!r}".format(
                    pheno["phenocode"]
                )
            )
        for key in keys_to_add:
            if not allow_missing_fields and key not in row:
                raise PheWebError(
                    "Trying to pull in the keys {}, but the row {} doesn't have them".format(
                        keys_to_add, row
                    )
                )
            if key in row:
                pheno[key] = row[key]
    return phenolist


def unique_phenocode(phenolist, new_column_name):
    # if new_column_name is None, that means that we want to keep all the columns independent.
    # so, for example, [{LDL, a, 5}, {LDL, b, 2}] -> [{LDL, [a,b], [2,5]}]
    # notice how the order got scrambed within each list.
    # if new_column_name is a string, then we make a new column by that name and put all the stuff with multiple values into it.
    # so, for example, [{LDL, a, 5}, {LDL, b, 2}] -> [{LDL, [{a,5},{b,2}]}].
    # notice how we can still see that `a` goes with `5` and `b` with `2`.
    if not all("phenocode" in pheno for pheno in phenolist):
        raise PheWebError(
            "At least one pheno doesn't have a 'phenocode', so you can't run unique-phenocode"
        )
    if not boltons.iterutils.same(pheno.keys() for pheno in phenolist):
        raise PheWebError(
            "Not all phenotypes have the same columns.  That probably not a problem, but I haven't thought through the implications yet."
        )
    phenocode_groups = boltons.iterutils.bucketize(
        phenolist, lambda p: p["phenocode"]
    ).values()
    columns_to_listify = set()
    for phenocode_group in phenocode_groups:
        for key in phenocode_group[0]:
            if not boltons.iterutils.same(pheno[key] for pheno in phenocode_group):
                columns_to_listify.add(key)
    print(
        "NOTE: the columns {!r} sometimes have multiple values for the same phenocode so we'll combine them.".format(
            list(columns_to_listify)
        )
    )
    if len(columns_to_listify) == 0:
        print("It looks like some lines are exact dupes of others. That's easy to fix.")
        new_phenolist = []
        for phenocode_group in phenocode_groups:
            assert boltons.iterutils.same(phenocode_group)
            new_phenolist.append(phenocode_group[0])
        return new_phenolist
    elif len(columns_to_listify) == 1 or new_column_name is None:
        new_phenolist = []
        for phenocode_group in phenocode_groups:
            new_pheno = {}
            for key in phenocode_group[0]:
                if key not in columns_to_listify:
                    new_pheno[key] = phenocode_group[0][key]
                    assert all(
                        row[key] == phenocode_group[0][key] for row in phenocode_group
                    )
                else:
                    if not boltons.iterutils.same(
                        type(row[key]) for row in phenocode_group
                    ):
                        raise PheWebError(
                            "ERROR: there are multiple types in the column {!r}, so I don't want to make it a list".format(
                                key
                            )
                        )
                    if isinstance(phenocode_group[0][key], list):
                        # TODO: assert that the elements of the lists are all the same type
                        items_to_add = itertools.chain.from_iterable(
                            row[key] for row in phenocode_group
                        )
                    else:
                        if not isinstance(
                            phenocode_group[0][key], (str, int, float, dict)
                        ):
                            raise PheWebError(
                                "Where did you even get the type {!r}?".format(
                                    type(phenocode_group[0][key])
                                )
                            )
                        items_to_add = (row[key] for row in phenocode_group)
                    new_pheno[key] = list(
                        set(_get_hashable(item) for item in items_to_add)
                    )
            new_phenolist.append(new_pheno)
        return new_phenolist
    else:
        new_phenolist = []
        print("Putting all new info into the column {!r}".format(
            new_column_name))
        for phenocode_group in phenocode_groups:
            new_pheno = {}
            for key in phenocode_group[0]:
                if key not in columns_to_listify:
                    new_pheno[key] = phenocode_group[0][key]
                    assert all(
                        row[key] == phenocode_group[0][key] for row in phenocode_group
                    )
            new_pheno[new_column_name] = []
            for row in phenocode_group:
                new_pheno[new_column_name].append(
                    {key: row[key] for key in columns_to_listify}
                )
            new_pheno[new_column_name] = list(
                set(_get_hashable(d) for d in new_pheno[new_column_name])
            )
            new_phenolist.append(new_pheno)
        return new_phenolist


def load_phenolist(filepath):
    if not os.path.exists(filepath):
        raise PheWebError("The filepath {!r} does not exist.".format(filepath))
    with open(filepath) as f:
        try:
            phenolist = json.load(f)
        except json.JSONDecodeError:
            raise PheWebError(
                "Failed to load json from {!r}.".format(filepath))
        return phenolist


def save_phenolist(phenolist, filepath=None):
    filepath = os.path.abspath(filepath)
    if os.path.exists(filepath):
        backup_file(filepath, "", "move")
    else:
        make_basedir(filepath)
    with open(os.path.join(filepath), "w") as f:
        write_phenolist_to_file(phenolist, f)
    all_columns = list(
        boltons.iterutils.unique(col for pheno in phenolist for col in pheno)
    )
    print(
        "NOTE: wrote {} phenotypes to {!r} with columns {!r}".format(
            len(phenolist), filepath, all_columns
        )
    )


def write_phenolist_to_file(phenolist, f):

    phenolist = sort_by_phenocode(phenolist)
    json.dump(phenolist, f, sort_keys=True, indent=1)


default_phenolist_filepath = get_filepath("phenolist", must_exist=False)


def run(argv):
    # TODO: replace -f with -p .  That's more clear for import-phenolist.
    # TODO: clean up that nasty usage, especially the {...}
    # TODO: its' awkward that some printing is to STDERR and some to STDOUT.  Use logger.

    import signal

    signal.signal(
        signal.SIGPIPE, signal.SIG_DFL
    )  # don't throw a messy exception when running `pheweb phenolist ... | head`

    import argparse

    parser = argparse.ArgumentParser()
    subparsers = parser.add_subparsers(dest="subcommand")
    subcommand_handlers = {}

    def add_subcommand(name):
        def dec(f):
            subcommand_handlers[name] = f
            return f

        return dec

    def modifies_phenolist(f):
        def f2(args):
            filepath = args.filepath or default_phenolist_filepath
            phenolist = load_phenolist(filepath)
            v = f(args, phenolist)
            if v is not None:
                phenolist = v
            save_phenolist(phenolist, filepath)

        return f2

    @add_subcommand("view")
    def view(args):
        filepath = args.filepath or default_phenolist_filepath
        phenolist = load_phenolist(filepath)
        write_phenolist_to_file(phenolist, sys.stdout)

    p = subparsers.add_parser("view", help="just print the file")
    p.add_argument(
        "-f",
        dest="filepath",
        help="output filepath (default: {!r})".format(
            default_phenolist_filepath),
    )

    @add_subcommand("glob")
    def glob(args):
        if args.simple_phenocode and args.star_is_phenocode:
            raise PheWebError(
                "You cannot use --star-is-phenocode and --simple-phenocode at the same time."
            )
        filepath = args.filepath or default_phenolist_filepath
        phenolist = get_phenolist_with_globs(
            args.patterns, star_is_phenocode=args.star_is_phenocode
        )
        if args.simple_phenocode:
            pattern = (
                r".*/(?:(?:epacts|pheno)[\.-]?)?"
                + r"([^/]+?)"
                + r"(?:\.chr(?:[1-9][0-9]?|X|Y|MT?)|\.epacts|\.gz|\.tsv|\.txt|\.csv)*$"
            )
            extract_phenocode_from_filepath(phenolist, pattern)
        save_phenolist(phenolist, filepath)

    p = subparsers.add_parser(
        "glob", help="use one or more shell-glob patterns to select association files"
    )
    p.add_argument("patterns", nargs="+",
                   help="one or more shell-glob patterns")
    p.add_argument(
        "-f",
        dest="filepath",
        help="output filepath (default: {!r})".format(
            default_phenolist_filepath),
    )
    p.add_argument(
        "--simple-phenocode",
        dest="simple_phenocode",
        action="store_true",
        help="Extract a simple phenocode from the end of each filepath",
    )
    p.add_argument(
        "--star-is-phenocode",
        dest="star_is_phenocode",
        action="store_true",
        help="Turn whatever text the * matches into the phenocode. Put quotes around the pattern, so that the shell doesn't interpret the *.",
    )

    @add_subcommand("extract-phenocode-from-filepath")
    @modifies_phenolist
    def extractPhenocode(args, phenolist):
        if args.simple:
            args.pattern = (
                r".*/(?:(?:epacts|pheno)[\.-]?)?"
                + r"([^/]+?)"
                + r"(?:\.epacts|\.gz|\.tsv)*$"
            )
        if not args.pattern:
            raise PheWebError(
                "You must either supply a pattern or use --simple")
        extract_phenocode_from_filepath(phenolist, args.pattern)

    p = subparsers.add_parser(
        "extract-phenocode-from-filepath",
        help="use a regex to extract phenocodes from association filepaths",
    )
    p.add_argument(
        "pattern",
        nargs="?",
        help="a perl-compatible regex pattern with one capture group",
    )
    p.add_argument(
        "-f",
        dest="filepath",
        help="pheno-list filepath, used for both input and output (default: {!r})".format(
            default_phenolist_filepath
        ),
    )
    p.add_argument(
        "--simple",
        dest="simple",
        action="store_true",
        help="just take whatever's between the last / and the first .",
    )

    @add_subcommand("unique-phenocode")
    @modifies_phenolist
    def uniquePhenocode(args, phenolist):
        return unique_phenocode(phenolist, args.new_column_name)

    p = subparsers.add_parser(
        "unique-phenocode", help="if multiple rows have the same phenocode, merge them"
    )
    p.add_argument(
        "--columns-are-independent",
        action="store_true",
        default=None,
        help="when merging rows, if multiple columns are different, just turn each of those columns into a list.",
    )
    p.add_argument(
        "--columns-are-related",
        dest="new_column_name",
        default=None,
        help="when merging rows, if multiple columns are different, add a new column with this name.",
    )
    p.add_argument(
        "-f",
        dest="filepath",
        help="pheno-list filepath, used for both input and output (default: {!r})".format(
            default_phenolist_filepath
        ),
    )

    @add_subcommand("verify")
    def verify(args):
        filepath = args.filepath or default_phenolist_filepath
        phenolist = load_phenolist(filepath)
        check_that_columns_are_present(
            phenolist, ["phenocode", "assoc_files"] + args.required_columns
        )
        check_that_phenocode_is_unique(phenolist)
        check_that_all_phenotypes_have_assoc_files(phenolist)
        check_that_num_samples_controls_cases_agree(phenolist)
        print("The {} phenotypes in {!r} look good.".format(
            len(phenolist), filepath))

    p = subparsers.add_parser(
        "verify",
        help="check that pheno-list is well-formed and could plausibly be used to make a pheweb",
    )
    p.add_argument(
        "-f",
        dest="filepath",
        help="pheno-list filepath to check (default: {!r})".format(
            default_phenolist_filepath
        ),
    )
    p.add_argument(
        "--required-columns",
        dest="required_columns",
        nargs="+",
        default=[],
        help="a list of column names that must be included in all phenotypes",
    )

    @add_subcommand("filter-phenotypes")
    @modifies_phenolist
    def filterPhenotypes(args, phenolist):
        if args.minimum_num_cases is not None:
            phenolist = filter_phenolist(
                phenolist,
                lambda p: p.get("num_cases", float(
                    "inf")) >= args.minimum_num_cases,
                "minimum_num_cases",
            )
        if args.minimum_num_controls is not None:
            phenolist = filter_phenolist(
                phenolist,
                lambda p: p.get("num_controls", float("inf"))
                >= args.minimum_num_controls,
                "minimum_num_controls",
            )
        if args.minimum_num_samples is not None:
            phenolist = filter_phenolist(
                phenolist,
                lambda p: p.get("num_samples", float("inf"))
                >= args.minimum_num_samples,
                "minimum_num_samples",
            )
        return phenolist

    p = subparsers.add_parser(
        "filter-phenotypes", help="filter the phenotypes using various rules"
    )
    p.add_argument(
        "-f",
        dest="filepath",
        help="pheno-list filepath, used for both input and output (default: {!r})".format(
            default_phenolist_filepath
        ),
    )
    p.add_argument(
        "--minimum-num-cases",
        dest="minimum_num_cases",
        type=int,
        help="remove any phenotypes with fewer than this number of cases",
    )
    p.add_argument(
        "--minimum-num-controls",
        dest="minimum_num_controls",
        type=int,
        help="remove any phenotypes with fewer than this number of controls",
    )
    p.add_argument(
        "--minimum-num-samples",
        dest="minimum_num_samples",
        type=int,
        help="remove any phenotypes with fewer than this number of samples",
    )

    @add_subcommand("hide-small-numbers-of-samples")
    @modifies_phenolist
    def hideSmallNumbersOfSamples(args, phenolist):
        return hide_small_numbers_of_samples(phenolist, args.minimum_visible_number)

    p = subparsers.add_parser(
        "hide-small-numbers-of-samples",
        help="if a phenotype has too few samples, cases, or controls, don't show the number",
    )
    p.add_argument(
        "-f",
        dest="filepath",
        help="pheno-list filepath, used for both input and output (default: {!r})".format(
            default_phenolist_filepath
        ),
    )
    p.add_argument(
        "--minimum-visible-number",
        dest="minimum_visible_number",
        type=int,
        help="the minimum number of samples, cases, or controls that will be visible",
    )

    @add_subcommand("read-info-from-association-files")
    @modifies_phenolist
    def readInfoFromAssociationFiles(args, phenolist):
        return extract_info_from_assoc_files(phenolist)

    p = subparsers.add_parser(
        "read-info-from-association-files",
        help="read per-pheno fields from association files",
    )
    p.add_argument(
        "-f",
        dest="filepath",
        help="pheno-list filepath, used for both input and output (default: {!r})".format(
            default_phenolist_filepath
        ),
    )

    @add_subcommand("append-phenolist")
    @modifies_phenolist
    def appendToPhenoList(args, phenolist):

        # Maybe determine file with extension:
        # append_suffixes = Path(args.append).suffixes
        # if not any([s in [".json", ".csv", ".tsv"] for s in append_suffixes]):
        #     return

        # pheno-list json file
        if args.append_file_type == "pheno-list":
            phenolist_new = load_phenolist(args.append)

        # Manifest file
        else:
            phenolist_new = import_phenolist(args.append, not args.no_header)
            phenolist_new = import_phenolist_post(
                phenolist_new, args.delimit_lists_with_pipe)

        # Deals with duplicated phenocode/stratification/ combination
        # Keeps only old phenolist versions
        phenolist = append_pheno_list(phenolist, phenolist_new)

        return phenolist

    p = subparsers.add_parser(
        "append-phenolist",
        help="append manifest/pheno-list to existing pheno-list.json file.",
    )

    p.add_argument(
        "append",
        help="pheno-list/manifest filepath to append.",
    )

    p.add_argument(
        "-append-file-type",
        dest="append_file_type",
        choices=["manifest", "pheno-list"],
        default="manifest",
    )

    # Maybe add something to detect if -f has an header
    p.add_argument(
        "--no-header",
        dest="no_header",
        action="store_true",
        help="whether input_filepath has no header, in which case columns will just be numbered",
    )

    p.add_argument(
        "--never-delimit-lists-with-pipe",
        dest="delimit_lists_with_pipe",
        action="store_false",
        help="whether to split any fields that contain pipes into lists",
    )

    p.add_argument(
        "-f",
        dest="filepath",
        help="pheno-list filepath, used for both input and output (default: {!r}).".format(
            default_phenolist_filepath
        ),
    )

    @add_subcommand("import-phenolist")
    def importPhenolist(args):
        filepath = args.filepath or default_phenolist_filepath

        # Some fields are required
        required_fields = ("phenocode", "phenostring",
                           "assoc_files", "num_samples")

        phenolist = import_phenolist(
            args.input_filepath, _import_phenolist_csv, required_fields)

        phenolist = import_phenolist_post(
            phenolist, args.delimit_lists_with_pipe)
        save_phenolist(phenolist, filepath)

    p = subparsers.add_parser(
        "import-phenolist",
        help="read a csv or tsv, optionally gzipped, and produce a json file",
    )
    p.add_argument("input_filepath", help="input filepath")
    p.add_argument(
        "-f",
        dest="filepath",
        help="output filepath (default: {!r})".format(
            default_phenolist_filepath),
    )
    p.add_argument(
        "--no-header",
        dest="no_header",
        action="store_true",
        help="whether input_filepath has no header, in which case columns will just be numbered",
    )
    p.add_argument(
        "--never-delimit-lists-with-pipe",
        dest="delimit_lists_with_pipe",
        action="store_false",
        help="whether to split any fields that contain pipes into lists",
    )
    # TODO: add option to strictly read a comma-delimited double-doublequote-escaped csv

    @add_subcommand("print-as-csv")
    def printAsCSV(args):
        filepath = args.filepath or default_phenolist_filepath
        phenolist = load_phenolist(filepath)
        print_as_csv(phenolist)

    p = subparsers.add_parser(
        "print-as-csv",
        help="Produce a csv file that could be read in by import-phenolist",
    )
    p.add_argument(
        "-f",
        dest="filepath",
        help="output filepath (default: {!r})".format(
            default_phenolist_filepath),
    )
    # TODO: maybe make this be `view --csv`

    @add_subcommand("keep-only-columns")
    @modifies_phenolist
    def keepOnlyColumns(args, phenolist):
        return keep_only_columns(phenolist, args.columns_to_keep)

    p = subparsers.add_parser("keep-only-columns", help="")
    p.add_argument(
        "-f",
        dest="filepath",
        help="pheno-list filepath, used for both input and output (default: {!r})".format(
            default_phenolist_filepath
        ),
    )
    p.add_argument(
        "columns_to_keep",
        nargs="+",
        help="a list of column names to keep in phenotypes -- the rest will be deleted",
    )

    @add_subcommand("rename-columns")
    @modifies_phenolist
    def renameColumns(args, phenolist):
        if len(args.renames) % 2 != 0:
            raise PheWebError(
                "You supplied {} arguments. That's not a multiple of two. How am I supposed to pair old names with new names if you don't give me the same number of each?".format(
                    len(args.renames)
                )
            )
        for oldname, newname in boltons.iterutils.chunked_iter(args.renames, 2):
            phenolist = rename_column(phenolist, oldname, newname)
        return phenolist

    p = subparsers.add_parser("rename-columns", help="")
    p.add_argument(
        "-f",
        dest="filepath",
        help="pheno-list filepath, used for both input and output (default: {!r})".format(
            default_phenolist_filepath
        ),
    )
    p.add_argument(
        "renames",
        nargs="+",
        help="columns to rename, in pairs, like this: <oldname> <newname> <oldname> <newname>...",
    )

    # TODO:
    # =====

    @add_subcommand("merge-in-info")
    @modifies_phenolist
    def mergeInInfo(args, phenolist):
        more_info_file = load_phenolist(
            args.file_with_more_info
        )  # TODO: maybe import_phenolist?
        phenolist = merge_in_info(
            phenolist, more_info_file, allow_missing_fields=args.allow_missing_fields
        )
        return phenolist

    p = subparsers.add_parser("merge-in-info", help="")
    p.add_argument(
        "-f",
        dest="filepath",
        help="pheno-list filepath, used for both input and output (default: {!r})".format(
            default_phenolist_filepath
        ),
    )
    p.add_argument(
        "--allow-missing-fields",
        action="store_true",
        help="Allow some fields to be missing on some phenotypes (unlike the default, which requires all phenotypes to have the same fields)",
    )
    p.add_argument(
        "file_with_more_info",
        help="a pheno-list file with more information to add to the main pheno-list file",
    )

    args = parser.parse_args(argv)
    if not args.subcommand:
        parser.parse_args(["-h"])
    subcommand_handlers[args.subcommand](args)
