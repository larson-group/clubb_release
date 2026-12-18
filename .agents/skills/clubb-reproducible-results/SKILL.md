---
name: clubb-reproducible-results
description: Hand over a short, readable script that reproduces a result, plot or numerical conclusion when the user asks for reproducible, interactive or "show me how" work, or the result is meant for someone else.
---

# Reproducible results

Use when the user asks for a result to be "reproducible" or "interactive",
asks how to reproduce or rerun it, or will show it to someone else (a
colleague, a PR, a meeting). Otherwise report the result as usual.

The script is for a person to read and rerun. It does not limit how the agent
works: explore with any commands needed, then hand over a script that
reproduces the final conclusion or artifact, such as "Fortran and JAX differ
by at most 1e-5 in `rtm`" or a plot.

## Write the script

- Write one short script in bash (or else in python if the bash script gets too complex) with numbered steps, usually: compile, run,
  analyze or plot. Start with a comment that says what it shows and how to
  call it; take a few arguments with defaults (for example the run length).
- Use the existing tools (`compile.py`, `run_scripts/run_scm.py`, pyplotgen)
  rather than reimplementing them. Keep an inline Python heredoc to at most
  10 lines; put longer analysis in a separate plain Python script next to
  the bash script, so it is readable with syntax highlighting. Prefer plain
  loops and clear names over compact tricks.
- Print the numbers that support the conclusion, and save any plot under
  `output/<script name>/`.
- When a result depends on random sampling, such as SILHS, run several seeds
  and show the spread; a single seed can reverse the conclusion.
- Target the user's current shell (repository Python environment, loaded
  modules). Do not add portability machinery; the user can ask for a fix when
  another environment needs one.

## Check it

Run the script from start to finish and check its output before handing it
over. Interactive commands can hide a missing step, such as a relative path
that breaks when CLUBB runs in another directory.

## Where it lives

- If the code the script needs is already in the current checkout, put the
  script in the repository root and do not stage it. The user can delete it or
  add it to the work branch, and then remove it before merging.
- If it needs code changes that do not belong on the work branch, such as a
  data dump, put the changes and the script on a throwaway branch or worktree
  and mark the commits `THROWAWAY:`.
- Do not push or include the script in a PR unless the user asks. Treat it as
  disposable once the work is done.

Add a script to this skill as an example only when the user asks.
[example_turbcoal_rain.sh](example_turbcoal_rain.sh) is the current example:
it compares the rico_silhs surface rain with and without P3 turbulent
coalescence over six seeds, with the analysis in
[example_turbcoal_rain.py](example_turbcoal_rain.py).

In the reply, give the command to run and the path of the output, then the
result.
