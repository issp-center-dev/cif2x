"""The parameter tables of getcif are kept in three places, and two of the
three must agree.

1. mp-api: the parameters of ``materials.summary.search`` and the fields of
   the summary document. This is where the tables come from.
2. getcif: ``QueryMaterialsProject.query_table`` and ``available_fields``.
   This is what getcif accepts, and what ``getcif -h`` prints.
3. The user guide (English and Japanese): the tables of the appendix.

The user guide documents what getcif accepts, so 2 and 3 must be identical;
a difference fails the test. A difference between 1 and 2 is not a defect by
itself: getcif converts the values by type and only supports what is in its
table, and CI installs the newest mp-api. It is reported as a warning so that
it is seen and decided on, at the latest before a release. Set the environment
variable ``GETCIF_STRICT_MP_API=1`` to turn that warning into a failure.
"""

import inspect
import os
import re
import warnings
from pathlib import Path

import pytest

from getcif.main import QueryMaterialsProject

DOCS = Path(__file__).resolve().parent.parent / "docs"
LANGS = ("en", "ja")


def _norm_type(text):
    return str(text).lower().replace(" ", "")


def _appendix(lang):
    return (DOCS / lang / "source" / "getcif" / "appendix" / "index.rst").read_text(encoding="utf-8")


def _manual_properties(lang):
    """{keyword: type} of the list-table of search conditions in the user guide."""
    text = _appendix(lang)
    start = text.index(".. _getcif-cond-table:")
    end = text.index("(fields)", start)
    rows = re.findall(r"^    \* - (.+)\n      - (.+)\n      - .+$", text[start:end], flags=re.M)
    return {key.strip(): typ.strip() for key, typ in rows if key.strip() != "Keyword"}


def _manual_fields(lang):
    """The fields listed in the literal block of the user guide, in order."""
    text = _appendix(lang)
    block = text[text.index(".. code:: text", text.index("(fields)")):]
    lines = block.split("\n")[1:]
    fields = []
    for line in lines:
        if line.strip() == "":
            if fields:
                break
            continue
        if not line.startswith("    "):
            break
        fields.append(line.strip())
    return fields


# --- the user guide and getcif: must be identical ---------------------------

@pytest.mark.parametrize("lang", LANGS)
def test_manual_lists_the_search_conditions_that_getcif_accepts(lang):
    manual = _manual_properties(lang)
    code = QueryMaterialsProject.query_table
    assert sorted(manual) == sorted(code), (
        f"docs/{lang}: only in the user guide {sorted(set(manual) - set(code))}, "
        f"only in getcif {sorted(set(code) - set(manual))}")
    differing = {key: (manual[key], code[key]) for key in code
                 if _norm_type(manual[key]) != _norm_type(code[key])}
    assert not differing, f"docs/{lang}: types differ (user guide, getcif): {differing}"


@pytest.mark.parametrize("lang", LANGS)
def test_manual_lists_the_fields_that_getcif_accepts(lang):
    assert _manual_fields(lang) == list(QueryMaterialsProject.available_fields)


@pytest.mark.parametrize("lang", LANGS)
def test_manual_states_the_mp_api_version_that_the_tables_follow(lang):
    # once for the search conditions and once for the fields
    stated = f"mp-api {QueryMaterialsProject.table_version}"
    assert _appendix(lang).count(stated) >= 2, f"docs/{lang}: '{stated}' is expected twice"


def test_the_parsers_of_this_test_find_the_tables():
    # a guard for the checks above: if the layout of the appendix changes,
    # the parsers must not silently compare two empty tables
    for lang in LANGS:
        assert len(_manual_properties(lang)) >= 40
        assert len(_manual_fields(lang)) >= 40


# --- getcif and mp-api: reported, not enforced ------------------------------

# parameters of search() that control the request rather than filter it; the
# user guide keeps these four as commented-out rows of the table
_CONTROL_PARAMETERS = {"num_chunks", "chunk_size", "all_fields", "fields"}


def _mp_api_tables():
    """({parameter: type}, [fields]) of the installed mp-api, without network."""
    from mp_api.client.routes.materials.summary import SummaryRester

    params = {}
    for name, param in inspect.signature(SummaryRester.search).parameters.items():
        if name == "self" or name.startswith("_") or name in _CONTROL_PARAMETERS:
            continue
        if param.kind in (inspect.Parameter.VAR_KEYWORD, inspect.Parameter.VAR_POSITIONAL):
            continue
        params[name] = param.annotation
    return params, list(SummaryRester.document_model.model_fields)


def _norm_annotation(annotation):
    text = annotation if isinstance(annotation, str) else str(annotation)
    text = text.replace("typing.", "").replace(" ", "")
    text = text.replace("|None", "").replace("None|", "")
    text = re.sub(r"[\w.]*\.(\w+)", r"\1", text)      # drop module prefixes
    return text.lower()


def _differences_from_mp_api():
    params, fields = _mp_api_tables()
    code = QueryMaterialsProject.query_table
    code_fields = list(QueryMaterialsProject.available_fields)
    found = []
    if set(params) - set(code):
        found.append("search conditions of mp-api that getcif does not have: "
                     + ", ".join(sorted(set(params) - set(code))))
    if set(code) - set(params):
        found.append("search conditions of getcif that mp-api does not have: "
                     + ", ".join(sorted(set(code) - set(params))))
    wider = [f"{key} (mp-api {_norm_annotation(params[key])}, getcif {_norm_type(code[key])})"
             for key in sorted(set(code) & set(params))
             if _norm_annotation(params[key]) != _norm_type(code[key])]
    if wider:
        found.append("types that differ: " + "; ".join(wider))
    if set(fields) - set(code_fields):
        found.append("fields of mp-api that getcif does not have: "
                     + ", ".join(sorted(set(fields) - set(code_fields))))
    if set(code_fields) - set(fields):
        found.append("fields of getcif that mp-api does not have: "
                     + ", ".join(sorted(set(code_fields) - set(fields))))
    return found


def test_differences_from_the_installed_mp_api_are_reported():
    pytest.importorskip("mp_api")
    from importlib.metadata import version

    try:
        found = _differences_from_mp_api()
    except Exception as e:
        # the layout of mp-api is not ours to rely on: an mp-api that cannot
        # be inspected in this way is reported, not a failure of cif2x
        warnings.warn("the tables of getcif could not be compared with mp-api {}: {}: {}".format(
            version("mp-api"), type(e).__name__, e), stacklevel=1)
        return
    if not found:
        return
    message = ("the tables of getcif, which follow mp-api {}, differ from the installed mp-api {}:\n  "
               .format(QueryMaterialsProject.table_version, version("mp-api"))
               + "\n  ".join(found)
               + "\nDecide whether to take them over (src/getcif/main.py and the "
                 "appendix of the user guide in both languages).")
    if os.environ.get("GETCIF_STRICT_MP_API"):
        pytest.fail(message)
    warnings.warn(message, stacklevel=1)
