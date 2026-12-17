#get wt and dcr2 data from NCBI
module load sratoolkit/3.0.0
while read line; do   
  fastq-dump --split-3 --outdir . $line
done < PlosGenet2023_SRR.txt

SRR24223888	Dsim_dcr2_rep2
SRR24223889	Dsim_dcr2_rep1
SRR24223890	Dsim_wXD1_rep2
SRR24223891	Dsim_wXD1_rep1

#unzip data
for i in $(find -name "*.gz"); do echo $i; mv $i .; done
for i in $(ls *.gz); do echo $i; /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch  "gzip -dk $i"; done

#trim Illumina adapters
module load cutadapt/3.1
for i in $(ls *_R1.fastq); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_64G_4h.sbatch "cutadapt -a AGATCGGAAGAGCACACGTCTGAACTCCAGTCA -A AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT -m 30 --pair-filter=any -j 40 --overlap 4 -o ${i/_R1.fastq/_R1.trmd.fq.gz} -p ${i/_R1.fastq/_R2.trmd.fq.gz} $i ${i/_R1.fastq/_R2.fastq} 1> $i.txt"; done
#stats after trimming
awk 'BEGIN{FS="\ "}($0~/Total\ read\ pairs\ processed/){total=$NF}($0~/Pairs\ written/){print FILENAME"\t"total"\t"$(NF-1)}' *.txt > trmd.xls

#filter out rRNA reads
module load bowtie2/2.4.4
for file in $(ls *_R1.rfmtd.trmd.fq.gz); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "bowtie2 -x /scratch/cgsb/gainetdinov/pipelines/rRNA/dsim_dmel_rRNA -1 $file -2 ${file/_R1.rfmtd.trmd.fq.gz/_R2.rfmtd.trmd.fq.gz} --very-fast -k 1 --no-mixed --no-discordant --un-conc-gz ${file/_R1.rfmtd.trmd.fq.gz/}.x_rRNA.fq.gz -S /dev/null 2> $file.x_rRNA.log"; done

#align with STAR
#encode parameters (with multimappers) on annotation with bookends
module load star/intel/2.7.11a
for file in $(find . -maxdepth 1 -name "*.x_rRNA.fq.1.gz"); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_24h.sbatch "STAR \
--runMode alignReads \
--limitOutSAMoneReadBytes 10000000 \
--readFilesCommand zcat \
--genomeDir /scratch/ig2486/lai/genomes/dsim_v3/STAR_index_all_bookend_rmsk \
--readFilesIn $file ${file/.x_rRNA.fq.1.gz/.x_rRNA.fq.2.gz} \
--runThreadN 8 \
--alignSJoverhangMin 8 \
--alignSJDBoverhangMin 1 \
--alignIntronMax 0 \
--alignIntronMin 20 \
--outFilterType BySJout \
--outFilterMultimapNmax -1 \
--outFilterMismatchNmax 999 \
--outFilterMismatchNoverReadLmax 0.05 \
--outFilterIntronMotifs None \
--genomeLoad NoSharedMemory \
--outFileNamePrefix $file.allmappers. \
--outSAMunmapped None \
--outReadsUnmapped None \
--outSJfilterReads Unique \
--chimSegmentMin 0 2>&1 1> $file.STARlog.txt"; done

#convert sam to sorted.bam
module load samtools/intel/1.14
for file in $(find . -maxdepth 1 -name "*.Aligned.out.sam"); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_64G_4h.sbatch "samtools view -@ 8 -b -f0x2 $file | samtools sort -@ 8 - -T $file.tmp -o ${file/.Aligned.out.sam/}.sorted.bam; samtools index ${file/.Aligned.out.sam/}.sorted.bam"; done

#make bedgraphs (normalized coverage for uniquely mapping reads)
module load bedtools/intel/2.29.2
for i in $(find . -name "*_R1.fastq.x_rRNA.1.fq.star_all_be_rmsk.sorted.bam"); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_64G_4h.sbatch "bedtools bamtobed -bed12 -tag NH -i $i | awk 'BEGIN{FS=OFS=\"\\t\"}(\$5==1){if(substr(\$4,length(\$4))==1){\$6=(\$6==\"+\"?\"-\":\"+\")}; print \$0}' > $i.unique.bed12; normscale=\$(awk '{a[\$4]++}END{for (j in a){total++};print 2000000/total}' $i.unique.bed12); bedtools genomecov -scale \$normscale -split -bg -strand + -i $i.unique.bed12 -g /scratch/ig2486/lai/genomes/dsim_v3/Drosophila_simulans_v3.genome > $i.plus; bedtools genomecov -scale \$normscale -split -bg -strand - -i $i.unique.bed12 -g /scratch/ig2486/lai/genomes/dsim_v3/Drosophila_simulans_v3.genome > $i.temp; awk '{print \$1\"\\t\"\$2\"\\t\"\$3\"\\t-\"\$4}' $i.temp > $i.minus ;cat $i.plus $i.minus | sort -k1,1 -k2,2n > $i.bedgraph; rm $i.minus $i.plus $i.temp $i.unique.bed12"; done

#convert bedgraphs to bigWigs
for i in $(find . -maxdepth 1 -name "*.bedgraph" ); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk '(\$4>0)' $i > $i.plus; awk '(\$4<0)' $i > $i.minus; /scratch/cgsb/gainetdinov/pipelines/bedGraphToBigWig $i.plus /scratch/ig2486/lai/genomes/dsim_v3/Drosophila_simulans_v3.genome $i.plus.bigWig; /scratch/cgsb/gainetdinov/pipelines/bedGraphToBigWig $i.minus /scratch/ig2486/lai/genomes/dsim_v3/Drosophila_simulans_v3.genome $i.minus.bigWig; rm $i.plus $i.minus"; done

#StringTie
module load bioinformatics/20251223
for i in $(find . -maxdepth 1 -name "*.star_all_be_rmsk.sorted.bam"); do /projects/rps/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "stringtie $i --rf -b $i.ctab_ds_al_be_ -p 8 -G /scratch/ig2486/lai/genomes/dsim_v3/dsim_v3_genes_n_all_bookend_n_nonoverlap_tes.gtf -A $i.gene_abund.tab_ds_al_be_te_ -e"; done

#DESeq2:HTSeq
module load htseq/0.13.5
for i in $(find . -maxdepth 1 -name "*.star_all_be_rmsk.sorted.bam"); do i=${i:2};  /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_24h.sbatch "htseq-count -f bam -r pos -s reverse -t exon -i gene_id -m union $i /scratch/ig2486/lai/genomes/dsim_v3/dsim_v3_genes_n_all_bookend_n_nonoverlap_tes.gtf > $i.htseq"; done
#add gene names
awk 'BEGIN{FS=OFS="\t"}(FNR==NR){names[$1]=$2}(FNR<NR)&&($1!~/__/){if(names[$1]!="."){$1=$1"_"names[$1]}; print > FILENAME".names"}(FNR<NR)&&($1~/__/){print > FILENAME".names"}' /scratch/ig2486/lai/genomes/dsim_v3/dm6_lifted_dsimv3_single_gene_name.txt *.htseq