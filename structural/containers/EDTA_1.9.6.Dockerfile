# EDTA 1.9.6 image used by the structural pipeline: the same steps as EDTA_1.9.6.def.
# The plain biocontainers image has busybox grep, which makes EDTA fail; this adds
# GNU grep/sed/gawk/findutils.
# Build for amd64 (also on an arm64 computer) and push:
#   docker buildx build --platform linux/amd64 -f EDTA_1.9.6.Dockerfile -t <user>/edta:1.9.6-gnu --push .
FROM --platform=linux/amd64 condaforge/miniforge3:24.3.0-0 AS build
RUN conda create -y -p /opt/gnu-tools --override-channels -c conda-forge grep sed gawk findutils \
 && conda clean -afy \
 && { [ -e /opt/gnu-tools/bin/awk ] || ln -s gawk /opt/gnu-tools/bin/awk; }

FROM --platform=linux/amd64 quay.io/biocontainers/edta:1.9.6--hdfd78af_2
COPY --from=build /opt/gnu-tools /opt/gnu-tools
ENV PATH=/opt/gnu-tools/bin:$PATH
# the checks of the .def: GNU grep first on PATH, EDTA and its programs present
RUN grep --version | head -1 | grep -q "GNU grep" \
 && echo abc | grep -oP 'a(?=b)' | grep -q '^a$' \
 && for t in EDTA.pl RepeatMasker TEsorter LTR_retriever gt ltr_finder mdust cd-hit-est blastn hmmscan perl python; do \
      command -v $t >/dev/null || { echo "MISSING: $t"; exit 1; }; done
