FROM ubuntu:22.04

ENV DEBIAN_FRONTEND=noninteractive
ENV GATK_VERSION=4.5.0.0

RUN apt-get update && apt-get install -y --no-install-recommends \
    ca-certificates \
    curl \
    wget \
    unzip \
    python3 \
    python-is-python3 \
    r-base \
    openjdk-17-jre-headless \
    fastqc \
    bwa \
    samtools \
    bcftools \
    tabix \
  && rm -rf /var/lib/apt/lists/*

RUN mkdir -p /opt/gatk \
  && curl -fsSL -o /tmp/gatk.zip \
    https://github.com/broadinstitute/gatk/releases/download/${GATK_VERSION}/gatk-${GATK_VERSION}.zip \
  && unzip /tmp/gatk.zip -d /opt/gatk \
  && ln -s /opt/gatk/gatk-${GATK_VERSION}/gatk /usr/local/bin/gatk \
  && rm -f /tmp/gatk.zip

WORKDIR /workspace
