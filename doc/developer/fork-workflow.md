# Contributing

This site documents [`kdoble48/moris`](https://github.com/kdoble48/moris), a fork of
[`kkmaute/moris`](https://github.com/kkmaute/moris), the University of Colorado repository.

## Branches

| Branch | Role |
|---|---|
| `develop` | integration branch; every pull request targets it, and this site is built from it |
| `main` | mirrors the last synchronization with the university's repository; not a development target |
| feature and fix branches | branched from `develop`, merged back through pull requests |

The two repositories are developed independently. The `sync-develop` workflow brings changes from the
university's repository into this one.

## Pull requests

- Branch from the current `origin/develop`.
- Keep a pull request to one topic.
- Build both trees and run the affected tests (see {doc}`testing`).
- State the measured effect of a build-system change on build time or binary size.
- Add a page for a new example (see [Example pages](documentation.md#example-pages)).

## Bug fixes

Describe a defect so that someone else can reproduce it:

- **Symptom** — what the user sees, with the exact log message.
- **Reproducer** — a deck and the commands that show the defect.
- **Cause** — the file and lines at fault.
- **Workaround** — what a deck can do without the fix.

Add a regression test with the fix, and run the original reproducer again before you open the pull
request.
