# FAQs
## How to start from alignment files?
In many cases, you probably already have indexed the reference genome and finished the alignments. In this case, you can skip the first step and directly go to `snaptools pre` which takes name-sorted bam or bed file as input. For `bam` file, cell barcodes need to be integrated into the read name as below:

```bash
$ samtools view demo.bam


```

