# The point-and-click window

`samvd_easy.py` — double-click it. No terminal, no commands, no typing beyond two optional
boxes.

## Why it is a separate file

Someone who cannot use a terminal cannot be told to run `python -m samvd --friendly`. A
file they can double-click is the whole point, so it sits at the top of the folder with a
name that says what it is, and it fixes `sys.path` to the folder it lives in before
importing anything — a double-clicked script can start with the working directory anywhere,
and "cannot find samvd" would be the end of the road for exactly the reader this is for.

## Why it holds no logic

`samvd_easy.py` imports tkinter at module scope, so on a machine without tkinter the module
cannot be imported and nothing in it can be tested. That is the one place logic must not
live, because it is the entry point for people least able to diagnose a failure.

So everything that can be wrong is in [`samvd/easy.py`](../samvd/easy.py): the questions and
their option values, turning answers into a `Profile`, parsing the two typed boxes, and the
build-and-save step. The window file is widgets. `gui/state.py` exists against `gui/app.py`
for the same reason, and the PVD audit that produced that split is the reason this one was
made the same way from the start rather than after the first bug.

The machine this was written on has no tkinter and no way to install it, so the window has
never been rendered. That is stated plainly rather than glossed: the layout is unverified,
and the first person to open it may find a widget in the wrong place. What is verified is
everything behind it, plus a set of static checks that parse the window's source without
importing it:

- every name it imports from the package exists — a missing one would otherwise fail only
  at the moment someone double-clicks
- `sys.path` is fixed before the first `from samvd.` import
- tkinter is imported defensively, and the fallback message names the install command
- it defines no questions of its own and never hand-builds a `Profile`, so it cannot drift
  from the validated versions
- every `_var` text box it creates is actually read when leaving a page
- every exit from the file-loading path lets the page be left
- failures reach a dialog rather than closing the window
- the source contains no phrasing that reads as medication advice, and does say what it is
  not

## The questions

Three, each with the answers to click and each explaining what it changes:

| Question | What it decides |
|---|---|
| Which antibody was found | Whether the two target-specific approaches apply at all |
| Still taking a statin | Whether the target is still being driven upward |
| Complement on the biopsy | Whether muscle protection has anything to block |

Then two optional typed boxes — the CK level, which decides the *order* of the suggestions,
and HLA typing, which matters only for one payload option — and a file picker for a sequence
file. All three are genuinely optional.

The last option of every question is the "I don't know" one, and `default_answers()` takes
the last option, so clicking straight through without reading lands on all-unknown. That
correctly holds back both target-specific arms. It is the failure that costs nothing instead
of the one that misleads, and a test asserts both the ordering and the outcome.

## The answer

Each approach that fits gets a card: what it does in one plain sentence, why it is ranked
where it is for these answers, then a small table — how fast, how lasting, how much of the
immune system it touches, what it actually involves — followed by what it will not do and
the caveats it carries. Approaches that do not fit get a card too, with why not and what
would change it, which for a reader looking at their own result is the only actionable half.

The at-a-glance table lives in `advise.py` as `AT_A_GLANCE` so the window and the terminal
walkthrough cannot drift apart on it.

A button writes the five design files into a folder on the Desktop, and the dialog afterwards
says which one to open first and repeats that these are laboratory design files rather than
a prescription.
