# Contributing to network-topology

## Pull request flow

`main` is protected: changes land only through pull requests, and direct pushes are blocked.

1. Branch from an up-to-date `main`:
   ```bash
   git switch main && git pull
   git switch -c my-change
   ```
2. Make small, atomic commits.
3. Before pushing, run the checks CI will run:
   ```bash
   pip install -e ".[test,lint]"
   ruff check .
   pytest -W error
   ```
4. Push the branch and open a pull request against `main`.
5. All CI checks (`test` on Python 3.10–3.13, including lint) must pass before merging.
6. Merge once the checks are green. Repository admins can force-merge a PR if needed.
