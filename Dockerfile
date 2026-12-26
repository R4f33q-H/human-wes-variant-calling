FROM python:3.10-slim

# Install bioinformatics tools
RUN apt-get update && apt-get install -y --no-install-recommends \
    build-essential \
    fastqc \
    samtools \
    bcftools \
    bwa \
    default-jre \
    && rm -rf /var/lib/apt/lists/*

# Set working directory
WORKDIR /app

# Install Python dependencies
COPY requirements.txt .

RUN pip install --no-cache-dir -r requirements.txt

# Copy pipeline script
COPY pipeline.py .

# Create input and output directories
RUN mkdir -p /app/data /app/results

# Default execution
ENTRYPOINT ["python", "pipeline.py"]