# GitHub Actions runner for the CTest workflows, on top of the Moris libraries image.
# See README.md before using it: this repository is public.

ARG DEPS_IMAGE=moris:deps
ARG RUNNER_VERSION=2.339.1

FROM ghcr.io/actions/actions-runner:${RUNNER_VERSION} AS runner

FROM ${DEPS_IMAGE}

RUN apt-get update \
    && apt-get install -y --no-install-recommends libicu70 libkrb5-3 \
    && rm -rf /var/lib/apt/lists/* \
    && useradd --create-home --uid 1001 --shell /bin/bash runner \
    && install -d -o runner -g runner /ccache /home/runner/actions-runner
COPY --from=runner --chown=runner:runner /home/runner /home/runner/actions-runner
COPY --chown=runner:runner bashrc_moris /home/runner/.bashrc_moris
COPY register.sh /usr/local/bin/register-runner
RUN chmod +x /usr/local/bin/register-runner

USER runner
ENV HOME=/home/runner CCACHE_MAXSIZE=20G
WORKDIR /home/runner/actions-runner
CMD ["./run.sh"]
