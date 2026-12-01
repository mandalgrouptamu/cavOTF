# Testing cavOTF from a checkout

Run these commands from the checkout you intend to test. An editable installation keeps the command-line entry point and the Python package tied to that checkout as you edit it.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -e . pytest
python -m pytest -q
```

The test suite uses lightweight calculators and does not require AIMNet2 model weights, DFTB+, or Slurm. Use `python -m pip install -e '.[aimnet2]'` in the same environment to run AIMNet2 calculations.

For a clean test of GitHub's `dev` branch alongside uncommitted edits, create a separate worktree from your existing checkout. Use a directory name that is available.

```bash
git fetch origin dev
git worktree add --detach ../cavotf-clean-dev origin/dev
cd ../cavotf-clean-dev
```

Then create the virtual environment and run the tests in the new worktree.
