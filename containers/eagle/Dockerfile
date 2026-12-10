# Eagle 2.4.1, the upstream release binary, built with OpenMP. bioconda's eagle2
# 2.4.1 is built without it, so it phases on one thread whatever --numThreads
# asks.
FROM debian:bookworm-slim
ARG EAGLE_URL=https://alkesgroup.broadinstitute.org/Eagle/downloads/Eagle_v2.4.1.tar.gz
ARG EAGLE_SHA256=e83a3cfc127a226f7067873353070030e003fcdce5043f7f687038d64d63473b
RUN apt-get update \
 && apt-get install -y --no-install-recommends ca-certificates curl libgomp1 \
 && rm -rf /var/lib/apt/lists/* \
 && curl -fsSL "$EAGLE_URL" -o /tmp/eagle.tar.gz \
 && echo "$EAGLE_SHA256  /tmp/eagle.tar.gz" | sha256sum -c - \
 && tar -xzf /tmp/eagle.tar.gz -C /tmp Eagle_v2.4.1/eagle \
 && cp /tmp/Eagle_v2.4.1/eagle /usr/local/bin/eagle && chmod +x /usr/local/bin/eagle \
 && rm -rf /tmp/Eagle_v2.4.1 /tmp/eagle.tar.gz \
 && eagle --help 2>&1 | grep -q "Eagle v2.4.1"
