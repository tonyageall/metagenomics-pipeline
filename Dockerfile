FROM condaforge/miniforge3:latest

# Install system deps
RUN apt-get update && apt-get install -y --no-install-recommends \
    procps curl unzip default-jre-headless locales && \
    echo "en_US.UTF-8 UTF-8" >> /etc/locale.gen && locale-gen en_US.UTF-8 && \
    rm -rf /var/lib/apt/lists/*

ENV LC_ALL=en_US.UTF-8
ENV LANG=en_US.UTF-8

# Install all bioinfo tools via conda
COPY environment.yml /tmp/environment.yml
RUN conda env update -n base -f /tmp/environment.yml && \
    conda clean --all --yes

# Install Nextclade CLI (detect arch)
RUN ARCH=$(uname -m) && \
    if [ "$ARCH" = "aarch64" ] || [ "$ARCH" = "arm64" ]; then \
        NCBIN="nextclade-aarch64-unknown-linux-gnu"; \
    else \
        NCBIN="nextclade-x86_64-unknown-linux-gnu"; \
    fi && \
    curl -fsSL "https://github.com/nextstrain/nextclade/releases/latest/download/${NCBIN}" -o /usr/local/bin/nextclade && \
    chmod +x /usr/local/bin/nextclade

WORKDIR /work
