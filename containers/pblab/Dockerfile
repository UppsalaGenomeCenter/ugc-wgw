# pblab — PacBio's preview HiFi tools (PacificBiosciences/pblab, BSD-3-Clause-Clear): pbalign (aligner; pbweave until
# release 20261021), pbhifiasm (a reimplementation of hifiasm, CPU), pbdv (a reimplementation of DeepVariant 1.10.0's
# PACBIO model, CPU or NVIDIA GPU of compute capability 7.5 or newer), pbsamoa, pbhappy, pbtruvari.
# One release tarball of binaries that need only glibc 2.17+ (pbdv carries its CUDA kernels and both models; on a
# GPU it needs the host's NVIDIA driver, which Apptainer's --nv provides). The base is upstream's own pb_wdl_base,
# by digest, for the samtools and bcftools (with plugins) the tasks use beside the tools. The tarball (20261210) has
# no LICENSE file: it comes from the repository at the release's tag, by checksum. See containers/README.md and
# docs/DESIGN.md §17 (pblab 20261021; 20261126b, 2026-11-28; 20261201b, 2026-12-02; 20261204, 2026-12-04; 20261210,
# 2026-12-16), §18
# (2026-11-11).
FROM debian:bookworm-slim@sha256:88200866dfff7ea7f5cbcb6ec7c8a701889efe6fe859fe64d6990e4b07ea4171 AS fetch
ARG PBLAB_VERSION=20261210
ARG PBLAB_SHA256=e1656cf425afc87fa10609f7485d13553cf599f6b584e96cfa97f7a779c9d623
ARG PBLAB_LICENSE_SHA256=677c0262a40cef0d95047a1c00e958c752afc8c2cf5180302ae05ded6bc595e9
RUN apt-get update && apt-get install -y --no-install-recommends ca-certificates curl xz-utils \
 && rm -rf /var/lib/apt/lists/*
RUN set -eux; cd /tmp; \
    curl -fsSLo pblab.tar.xz "https://github.com/PacificBiosciences/pblab/releases/download/${PBLAB_VERSION}/pblab-${PBLAB_VERSION}-linux-x86_64.tar.xz"; \
    echo "${PBLAB_SHA256}  pblab.tar.xz" | sha256sum -c -; \
    mkdir /opt/pblab; tar -xJf pblab.tar.xz -C /opt/pblab --strip-components=1 --no-same-owner; \
    cd /opt/pblab/bin; sha256sum -c ../SHA256SUMS; \
    curl -fsSLo /opt/pblab/LICENSE "https://raw.githubusercontent.com/PacificBiosciences/pblab/${PBLAB_VERSION}/LICENSE"; \
    echo "${PBLAB_LICENSE_SHA256}  /opt/pblab/LICENSE" | sha256sum -c -; \
    rm -rf /tmp/*

FROM quay.io/pacbio/pb_wdl_base@sha256:03cb3c01937eccc907f8ad71c87b258581504572205fe3f31a657e318f3564ae
COPY --from=fetch /opt/pblab/bin/ /usr/local/bin/
COPY --from=fetch /opt/pblab/LICENSE /usr/share/licenses/pblab/LICENSE
RUN set -eux; pbalign --version | grep -q 'pbalign 26.3.99 (commit ef4d30c)'; \
    pbhifiasm --version | grep -q 'pbhifiasm 26.3.99 (commit v0.2.1-698-g3e6762c)'; \
    pbdv --version | grep -q 'pbdv 26.3.99 (commit v26.3.99-somatic.2-7-g0ecfbaf)'; \
    samtools --version | head -1; bcftools plugin -l | grep -qx setGT
