"""Every message that cif2x and getcif show for a fault of the input has an
entry on the troubleshooting page of the user guide (English and Japanese).

The messages are taken from the source: the text of every exception that is
raised with a message, and of every warning or error that is logged. The
entries are the phrases set in bold on the page; they are written as the
message itself, with ``...`` where a file name or a value goes and often cut
short after the part that identifies the message.

A message is covered when one of the bold phrases matches its beginning,
where ``...`` in the phrase stands for anything and a value in the message
stands for a short piece of the phrase (``task N: 'mode' is required`` for
``task {idx}: '{key}' is required``). What cannot be matched this way is
listed below, by its text with ``…`` for the values:

- ``COVERED_BY``: messages that reach the user inside another one, or under a
  heading that is not the message; the phrase named must be on the page.
- ``NOT_DOCUMENTED``: messages that need no entry, with the reason.

The test fails for a message that is in neither list and matches no phrase
(a new message without an entry), and for a list item that no longer exists
in the source.
"""

import ast
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
SRC = ROOT / "src"
LANGS = ("en", "ja")

# a value in a message may stand for this many characters of a phrase
VALUE_SPAN = 24
# messages with less literal text than this cannot be matched by a phrase
MIN_LITERAL = 10

TEMPLATE_FAULT = "template file ...: ..."
PSEUDO_FILES = "pp_file / cutoff_file / pseudo_dir not specified"
NO_SUCH_FILE = "[Errno 2] No such file or directory"

COVERED_BY = {
    # faults of a template, shown as "template file <name>: <fault>"
    "the option block is not closed (end_option is missing).": TEMPLATE_FAULT,
    "the input ends where '…' is expected…. All items up to the atom positions must be given; "
    "the values of the lattice, the types and the atoms may be placeholders.": TEMPLATE_FAULT,
    "'…' must be a non-negative integer, but '…' is found; an item before it may be missing.": TEMPLATE_FAULT,
    "more than one option block is given.": TEMPLATE_FAULT,
    "the option sub-block begin_… is not closed (… is missing).": TEMPLATE_FAULT,
    "the block '<…' that starts at line … is not closed ('…>' is missing).": TEMPLATE_FAULT,
    "the block '<…' (line …) is closed by '…'; expected '…>'.": TEMPLATE_FAULT,
    "a block starts with '<' but has no name ('<Keyword' is expected).": TEMPLATE_FAULT,
    "the keyword '…' has no value.": TEMPLATE_FAULT,
    "QE template: namelist &… appears more than once.": "template file ...: QE template: ...",
    "QE template: cannot parse namelists: …": "template file ...: QE template: ...",
    # the three files of the optional section share one entry
    "pseudo_dir not specified": PSEUDO_FILES,
    "pseudo_dir … not found": PSEUDO_FILES,
    "pp_file not specified": PSEUDO_FILES,
    "pp_file … not found": PSEUDO_FILES,
    "cutoff_file not specified": PSEUDO_FILES,
    "cutoff_file … not found": PSEUDO_FILES,
    # "<file>: <reason>" when a pseudopotential file cannot be opened
    # (cif2x and cif2x-pp-cutoff)
    "…: …": NO_SUCH_FILE,
    # a warning of pymatgen passed on with this prefix
    "band path: …": "band path: The input structure does not match",
}

NOT_DOCUMENTED = {
    "…": "shows the message of the error that is being reported",
    "module … has no attribute …": "internal: attribute lookup of cif2x.main",
    "mode not specified. assumed generic":
        "not reachable from the command line: mode is a required key",
    "No finite magnetic moment is found.":
        "not reachable: moments that are all zero are treated as non-magnetic",
    "unknown query type …": "internal: the types of getcif's own table",
    "unknown format …": "internal: the command line always asks for text",
    # cif2x-sqs: shown by the argument parser as a usage error, with the option
    "… is not a positive integer": "usage error of cif2x-sqs, shown with the option",
    "… is not a positive number": "usage error of cif2x-sqs, shown with the option",
    "… is neither a positive integer nor three of them as in 2x2x2":
        "usage error of cif2x-sqs, shown with the option",
    "unknown scaling …: give the number of cells (one positive integer) or the "
    "repetitions along a, b and c (three).":
        "not reachable from the command line: -n is checked by the argument parser",
    "unknown method …: use ….":
        "not reachable from the command line: --method is checked by the argument parser",
    "unknown reduction …: use LLL, niggli or None.":
        "not reachable from the command line: --reduction is checked by the argument parser",
    "unknown seed …: give 0 or a positive integer.":
        "not reachable from the command line: --seed is checked by the argument parser",
    "unknown instances …: give 1 or more.":
        "not reachable from the command line: --instances is checked by the argument parser",
    "… is not an integer of 0 or more": "usage error of cif2x-sqs, shown with the option",
}


# --- the messages in the source ---------------------------------------------

def _tokens(node, fmt=False):
    """Literal text (str) and values filled in at run time (None), in order."""
    if isinstance(node, ast.Constant) and isinstance(node.value, str):
        if not fmt:
            return [node.value]
        text = node.value.replace("{{", "\0").replace("}}", "\1")
        out = []
        for i, part in enumerate(re.split(r"\{[^{}]*\}", text)):
            if i:
                out.append(None)
            out.append(part.replace("\0", "{").replace("\1", "}"))
        return out
    if isinstance(node, ast.JoinedStr):
        out = []
        for value in node.values:
            out += _tokens(value) if isinstance(value, ast.Constant) else [None]
        return out
    if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute) \
            and node.func.attr == "format":
        return _tokens(node.func.value, fmt=True)
    if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Add):
        return _tokens(node.left, fmt) + _tokens(node.right, fmt)
    if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Mod):
        return _percent(_tokens(node.left))
    return [None]


def _percent(tokens):
    out = []
    for token in tokens:
        if token is None:
            out.append(None)
            continue
        for i, part in enumerate(re.split(r"%[-0-9.]*[sdrfg]", token)):
            if i:
                out.append(None)
            out.append(part)
    return out


def _skeleton(tokens):
    """The message with … for every value; runs of values count as one."""
    text = "".join("…" if t is None else t for t in tokens)
    return re.sub(r"\s+", " ", re.sub(r"…+", "…", text)).strip()


def _source_messages():
    """{skeleton: [where, ...]} for every message raised or logged in src/."""
    found = {}
    for path in sorted(SRC.rglob("*.py")):
        tree = ast.parse(path.read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            if isinstance(node, ast.Raise) and isinstance(node.exc, ast.Call) and node.exc.args:
                tokens = _tokens(node.exc.args[0])
            elif isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute) \
                    and node.func.attr in ("warning", "error", "critical") and node.args:
                tokens = _tokens(node.args[0])
                if len(node.args) > 1:
                    tokens = _percent(tokens)
            else:
                continue
            where = "{}:{}".format(path.relative_to(SRC), node.lineno)
            found.setdefault(_skeleton(tokens), []).append(where)
    return found


# --- the entries of the page ------------------------------------------------

def _page(lang):
    path = ROOT / "docs" / lang / "source" / "appendix" / "troubleshooting.rst"
    return re.sub(r"\s+", " ", path.read_text(encoding="utf-8"))


def _phrases(lang):
    """The phrases set in bold on the page."""
    return [p.strip() for p in re.findall(r"\*\*(.+?)\*\*", _page(lang))]


def _pattern(text, wildcard):
    """Characters of ``text``, with None for every ``wildcard``."""
    out = []
    for i, part in enumerate(text.split(wildcard)):
        if i:
            out.append(None)
        out.extend(part)
    return out


def _matches(message, phrase):
    """Whether ``phrase`` (a page entry) matches the beginning of ``message``.

    Both are lists of characters and None. None in the phrase (``...``)
    stands for any text of the message; None in the message (a value) stands
    for at most VALUE_SPAN literal characters of the phrase.
    """
    n, m = len(message), len(phrase)
    ok = [[False] * (m + 1) for _ in range(n + 1)]
    for i in range(n, -1, -1):
        for j in range(m, -1, -1):
            if j == m:
                ok[i][j] = True
            elif i == n:
                ok[i][j] = phrase[j] is None and ok[i][j + 1]
            else:
                hit = False
                if phrase[j] is None:
                    hit = ok[i][j + 1] or ok[i + 1][j]
                if not hit and message[i] is None:
                    for span in range(0, VALUE_SPAN + 1):
                        if j + span > m or (span and phrase[j + span - 1] is None):
                            break
                        if ok[i + 1][j + span]:
                            hit = True
                            break
                if not hit and message[i] is not None and phrase[j] is not None:
                    hit = message[i] == phrase[j] and ok[i + 1][j + 1]
                ok[i][j] = hit
    return ok[0][0]


def _covering_phrase(skeleton, phrases):
    literal = skeleton.replace("…", "")
    if len(literal.strip()) < MIN_LITERAL:
        return None
    message = _pattern(skeleton, "…")
    for phrase in phrases:
        if len(phrase.replace("...", "").strip()) < 7:      # "POTCAR:" is the shortest
            continue
        # cheap test first: most of the longer words of the phrase must occur
        # in the message (not all: a value may stand for one, as for 'mode')
        words = [w for w in phrase.replace("...", " ").split() if len(w) >= 5]
        if words and 2 * sum(w in skeleton for w in words) < len(words):
            continue
        if _matches(message, _pattern(phrase, "...")):
            return phrase
    return None


# --- tests --------------------------------------------------------------------

def test_the_matcher_itself():
    def covered(skeleton, phrase):
        return _covering_phrase(skeleton, [phrase]) is not None

    # cut short after the identifying part; values stand for 'mode' and N
    assert covered("pw.x input requires a &system namelist; add one to the template",
                   "pw.x input requires a &system namelist; ...")
    assert covered("task …: '…' is required for target '…'.",
                   "task N: 'mode' is required for target '...'")
    # the same words later in another message do not count
    assert not covered("atom … (…): moment … muB exceeds the … valence electrons of its pseudopotential.",
                       "starting_magnetization(i): moment ... muB exceeds the valence charge ... of ...; clipped to ±1")
    # a value does not stand for a long piece of a phrase
    assert not covered("pseudo_dir … not found",
                       "...: [Errno 2] No such file or directory: ...")
    # too little literal text to be matched at all
    assert not covered("…: …", "...: unknown pseudopotential file format")


def test_the_lists_name_messages_that_exist():
    messages = _source_messages()
    for listed in list(COVERED_BY) + list(NOT_DOCUMENTED):
        assert listed in messages, f"no such message in src/ any more: {listed!r}"
    assert not set(COVERED_BY) & set(NOT_DOCUMENTED)


@pytest.mark.parametrize("lang", LANGS)
def test_every_message_has_an_entry(lang):
    page = _page(lang)
    phrases = _phrases(lang)
    missing = []
    for skeleton, where in sorted(_source_messages().items()):
        if skeleton in NOT_DOCUMENTED:
            continue
        if skeleton in COVERED_BY:
            if COVERED_BY[skeleton] not in page:
                missing.append(f"{skeleton!r} ({where[0]}): the entry "
                               f"{COVERED_BY[skeleton]!r} is not on the page")
            continue
        if _covering_phrase(skeleton, phrases) is None:
            missing.append(f"{skeleton!r} ({where[0]})")
    assert not missing, (
        f"messages without an entry on the troubleshooting page ({lang}):\n  "
        + "\n  ".join(missing)
        + "\nAdd an entry in bold, or list the message in COVERED_BY or "
          "NOT_DOCUMENTED of this test.")
