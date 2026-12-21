# power.ctepd

R package for power and sample size calculations in clinical trials and
epidemiology.

## Workflow

- Push changes directly to `master`. Do not open pull requests.
- Before committing, show the old and new code and wait for the
  maintainer’s approval (“commit and push”). Do not commit or push
  without it.
- Run `R CMD check --no-manual` on the built package before proposing a
  release; it currently passes with Status: OK.

## Package notes

- Keep `pwr` and `survexp.fr` in `Depends`, even though no code uses
  them yet: they are planned for future use.
- Internal helpers start with a dot (`.getQs`, `.getQe`, `.qrV`,
  `.kerneldens`) so that `exportPattern("^[[:alpha:]]+")` does not
  export them.
- `survexp.ca` stores daily hazards (age cutpoints in days); multiply by
  365.25 for annual rates.
- Tests are not a priority for now.
- Examples: keep simulations, bootstraps and other replications very
  small (e.g. `nsim = 3`, `B = 10`), even inside `\donttest{}`, so every
  example runs in well under 5 seconds.
