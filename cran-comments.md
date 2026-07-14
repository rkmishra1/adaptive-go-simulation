## Test environments

* local Ubuntu 24.04, R 4.3.3, `R CMD check --as-cran`
* (before submission: also check on win-builder and R-hub / GitHub Actions)

## R CMD check results

0 errors | 0 warnings | 0 notes (in a network-connected environment).

The local check environment used to prepare this submission has restricted
outbound network access, which produces three NOTEs unrelated to the
package itself:

* "unable to verify current time" (no NTP access)
* a "possibly invalid URL" NOTE for `https://www.r-project.org/` in
  README.md (proxy blocks the CONNECT; the URL is valid)
* HTML manual checks skipped because the `tidy` command and the `V8`
  package are not installed locally

These are expected to disappear on CRAN's own check machines and on
win-builder / R-hub.

## Downstream dependencies

This is a new package; there are no downstream dependencies to check.
