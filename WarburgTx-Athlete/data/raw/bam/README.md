# BAM Files

Pre-aligned BAM files are **not tracked in git** (too large, potentially sensitive).

## Where the files are

Document the location of your BAM files here:

- Local path: `/path/to/your/bam/files/`
- External drive: `/Volumes/MyDrive/WarburgData/bam/`
- Cloud: `s3://warburgTx-data/bam/`

## How to link files locally

```bash
# Example: files on external SSD
ln -s /Volumes/MyDrive/WarburgData/bam/ATHLETE_001.bam     data/raw/bam/ATHLETE_001.bam
ln -s /Volumes/MyDrive/WarburgData/bam/ATHLETE_001.bam.bai data/raw/bam/ATHLETE_001.bam.bai
```

## BAM provenance — fill this in

Record the aligner and reference used so downstream Salmon quantification is configured correctly:

- **Aligner:** (e.g. STAR 2.7.11a)
- **Reference genome:** (e.g. GRCh38 / GENCODE v44)
- **Strandedness:** (e.g. forward / reverse / unstranded)
- **Date aligned:**
