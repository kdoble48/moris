# GitHub Actions runner in Docker

Runs the jobs of `.github/workflows` that ask for `[self-hosted, Linux, X64]`, one at a time.

## Before you start

This repository is public, so anyone can open a pull request, and a job runs the code in it.
GitHub [advises against](https://docs.github.com/en/actions/reference/security/secure-use)
self-hosted runners on public repositories. Do this first:

1. Open **Settings > Actions > General**.
2. Under "Approval for running fork pull request workflows from contributors", choose
   **Require approval for all external contributors**, and save.

After that, approve a run only when you have read its changes, including the workflow files.

The container has no host folders, no Docker socket and no extra rights. Two risks remain. Jobs
can reach your network, including services on this computer that accept connections from Docker.
The runner also keeps its work folder and compiler cache between jobs, so a bad job could affect
later ones. If you approved something you should not have, remove the runner and its volumes.

## Set up

Build the `moris:deps` image first (see `docker/README.md`). Then, in this folder:

```sh
docker compose build
docker compose run --rm runner register-runner
docker compose up -d
```

`register-runner` asks for a token. Get one from **Settings > Actions > Runners > New self-hosted
runner**, where it appears after `--token`. It is valid for one hour and used once.

## Everyday use

```sh
docker compose logs -f     # watch
docker compose stop        # pause; `docker compose start` resumes
docker compose down -v     # delete the runner's files and cache
```

Before `down -v`, remove the runner under **Settings > Actions > Runners**.

It uses up to 16 processors and 24 GB of memory. Change `cpus` and `mem_limit` in `compose.yaml`.

`bashrc_moris` turns off PETSc, SLEPc, PARDISO, MUMPS, GCMMA, SNOPT and L-BFGS-B, which the image
does not contain. Tests that need them fail here.
