# syntax=docker/dockerfile:1
#
# hifiasm 0.25.0 with the performance changes from https://github.com/armintoepfer/hifiasm (branch speedup),
# built from source at a pinned commit. The branch is the 0.25.0 release (ec9a8b2) plus 24 commits aimed at
# speed and memory use; the PR that added this file compares its assemblies with stock 0.25.0.
#
# Build (linux/amd64; the runtime selects AVX-512 kernels when the CPU has them):
#   docker buildx build --platform linux/amd64 -t fast_hifiasm:<tag> docker/fast_hifiasm
#
# The version string gets a "-fast-<commit>" suffix, so task logs tell this build apart from stock hifiasm.

ARG HIFIASM_REPO=https://github.com/armintoepfer/hifiasm.git
ARG HIFIASM_COMMIT=7b1cfe42591da45530b870d446b281612fc7d28d

FROM debian:bookworm@sha256:1d04200c2ece1d4d75a2a6f8e11ebce7d86a2ae28b34bb2c9cbb3ee9f4953e75 AS build
ARG HIFIASM_REPO
ARG HIFIASM_COMMIT

RUN apt-get update \
	&& apt-get install -y --no-install-recommends ca-certificates git g++ make zlib1g-dev \
	&& rm -rf /var/lib/apt/lists/*

WORKDIR /src
RUN git clone "${HIFIASM_REPO}" hifiasm \
	&& cd hifiasm \
	&& git checkout --detach "${HIFIASM_COMMIT}" \
	&& sed -i "s/^#define HA_VERSION \"\(.*\)\"/#define HA_VERSION \"\1-fast-$(git rev-parse --short=7 HEAD)\"/" CommandLines.h \
	&& make -j"$(nproc)" \
	&& ./hifiasm --version

FROM debian:bookworm-slim@sha256:e67eeead736ff7bbe258ef088bff683635c561b1fcfefad0806c1df4ab49ce0e
ARG HIFIASM_REPO
ARG HIFIASM_COMMIT

# hifiasm links against zlib and libstdc++; procps provides ps/top for task monitoring
RUN apt-get update \
	&& apt-get install -y --no-install-recommends zlib1g libstdc++6 procps \
	&& rm -rf /var/lib/apt/lists/*

COPY --from=build /src/hifiasm/hifiasm /usr/local/bin/hifiasm
COPY --from=build /src/hifiasm/LICENSE /usr/share/doc/hifiasm/LICENSE

RUN hifiasm --version

LABEL org.opencontainers.image.title="fast_hifiasm" \
	org.opencontainers.image.source="${HIFIASM_REPO}" \
	org.opencontainers.image.revision="${HIFIASM_COMMIT}" \
	org.opencontainers.image.licenses="MIT"

CMD ["hifiasm", "--version"]
