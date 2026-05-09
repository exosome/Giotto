# FASTQ Files

Raw FASTQ files are **not tracked in git** (too large, potentially sensitive).

## Where the files are

Document the location of your raw FASTQ files here:

- Local path: `/path/to/your/fastq/files/`
- External drive: `/Volumes/MyDrive/WarburgData/fastq/`
- Cloud: `s3://warburgTx-data/fastq/`

## How to link files locally

Create symlinks in this directory pointing to your actual files:

```bash
# Example: files on external SSD at /Volumes/MyDrive/WarburgData/fastq/
ln -s /Volumes/MyDrive/WarburgData/fastq/ATHLETE_001_R1.fastq.gz \
      data/raw/fastq/ATHLETE_001_R1.fastq.gz
ln -s /Volumes/MyDrive/WarburgData/fastq/ATHLETE_001_R2.fastq.gz \
      data/raw/fastq/ATHLETE_001_R2.fastq.gz
# Repeat for each sample
```

## Expected naming convention

`{SAMPLE_ID}_R1.fastq.gz` and `{SAMPLE_ID}_R2.fastq.gz` for paired-end  
`{SAMPLE_ID}.fastq.gz` for single-end
