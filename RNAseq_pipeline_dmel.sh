#unzip data
#unzip in folders (e.g., AVITI)
for i in $(find -name "*.gz"); do echo $i; mv $i .; done
for i in $(ls *.gz); do echo $i; /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch  "gzip -d $i"; done


#monitor jobs
squeue -u ig2486 | sort
wc -l *.err; wc -l *.out
rm *.err *.out *.bsub

#reformat UMIs
module load anaconda2/2019.10
for i in `ls *_R1.fastq`; do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "python2 /scratch/cgsb/gainetdinov/pipelines/reformat_umi_fastq.py -q 10 -l $i -r ${i/_R1/_R2} -L $i.reformated  -R ${i/_R1/_R2}.reformated 2> $i.umi" ; done
#stats after reformatting
awk '($0~/Total:/){total=$NF}($0~/pairs/){print FILENAME"\t"total"\t"$NF}' *.umi > rfrmt.xls

#trim Illumina adapters
module load cutadapt/3.1
for i in $(ls *_R1.fastq.reformated); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_64G_4h.sbatch "cutadapt -a AGATCGGAAGAGCACACGTCTGAACTCCAGTCA -A AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT -m 30 --pair-filter=any -j 40 --overlap 4 -o ${i/_R1.fastq.reformated/_R1.rfmtd.trmd.fq.gz} -p ${i/_R1.fastq.reformated/_R2.rfmtd.trmd.fq.gz} $i ${i/_R1.fastq.reformated/_R2.fastq.reformated} 1> $i.txt"; done
#stats after trimming
awk 'BEGIN{FS="\ "}($0~/Total\ read\ pairs\ processed/){total=$NF}($0~/Pairs\ written/){print FILENAME"\t"total"\t"$(NF-1)}' *.txt > trmd.xls


#conform aviti to nextseq2000 by trimming reads to 106nt + 106nt and taking every second read
#for i in `find . -maxdepth 1 -name "*.reformated"`; do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch " awk 'BEGIN{FS=OFS=\"\\t\"}(FNR%8==1){print;getline;print substr(\$1,1,106);getline;print; getline;print substr(\$1,1,106)}' $i > $i.trmd"; done


#filter out rRNA reads
module load bowtie2/2.4.4
for file in $(ls *_R1.rfmtd.trmd.fq.gz); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "bowtie2 -x /scratch/cgsb/gainetdinov/pipelines/dm6/dm6_rRNA -1 $file -2 ${file/_R1.rfmtd.trmd.fq.gz/_R2.rfmtd.trmd.fq.gz} --very-fast -k 1 --no-mixed --no-discordant --un-conc-gz ${file/_R1.rfmtd.trmd.fq.gz/}.x_rRNA.fq.gz -S /dev/null 2> $file.x_rRNA.log"; done



#align with STAR
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

#dm6 encode parameters (with multimappers) on annotation with bookends
module swap intel/19.1.2 intel/2023.1.0
module load star/intel/2.7.11a
for file in $(find . -maxdepth 1 -name "*.x_rRNA.fq.1.gz"); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_24h.sbatch "STAR \
--runMode alignReads \
--limitOutSAMoneReadBytes 10000000 \
--readFilesCommand zcat \
--genomeDir /scratch/ig2486/lai/genomes/dmel/dm6.46.59_n_bookend_STAR \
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


#stats after alignment
awk '($0~/Number of input reads/){input_reads=$NF}($0~/Uniquely mapped reads number/){uniq_reads=$NF}($0~/Number of reads mapped to too many loci/){multi_reads=$NF;print FILENAME"\t"input_reads"\t"uniq_reads"\t"multi_reads"\t"input_reads-uniq_reads-multi_reads}' *.Log.final.out > STAR.stats.xls


#Keep only concordantly aligned, remove duplicates and convert sam to sorted.bam
module swap intel/2023.1.0 intel/19.1.2
module load samtools/intel/1.14
for file in $(find . -name "*.x_rRNA.fq.1.gz.allmappers.Aligned.out.sam"); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_128G_4h.sbatch "samtools view -@ 8 -h -f0x2 $file | awk 'BEGIN{FS=OFS=\"\\t\"}{if(substr(\$1,1,1)==\"@\"){print}else{umi=substr(\$1,index(\$1,\"_\")+1);if(dup[\$3\":\"\$4\":\"\$6\":\"\$9\":\"umi]==\"\"){dup[\$3\":\"\$4\":\"\$6\":\"\$9\":\"umi]=1;print;getline;print}else{getline}}}' | samtools view -@ 8 -f0x2 -b - | samtools sort -@ 8 - -T $file.tmp -o ${file/.Aligned.out.sam/}.sorted.bam; samtools index ${file/.Aligned.out.sam/}.sorted.bam"; done

#make bedgraphs (normalized coverage for uniquely mapping reads)
module load bedtools/intel/2.29.2
for i in $(find . -name "*.x_rRNA.fq.1.gz.allmappers.sorted.bam"); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_64G_4h.sbatch "bedtools bamtobed -bed12 -tag NH -i $i | awk 'BEGIN{FS=OFS=\"\\t\"}(\$5==1){if(substr(\$4,length(\$4))==1){\$6=(\$6==\"+\"?\"-\":\"+\")}; print \$0}' > $i.unique.bed12; normscale=\$(awk '{a[\$4]++}END{for (j in a){total++};print 2000000/total}' $i.unique.bed12); bedtools genomecov -scale \$normscale -split -bg -strand + -i $i.unique.bed12 -g /scratch/cgsb/gainetdinov/pipelines/dm6/dm6.46.59.genome > $i.plus; bedtools genomecov -scale \$normscale -split -bg -strand - -i $i.unique.bed12 -g /scratch/cgsb/gainetdinov/pipelines/dm6/dm6.46.59.genome > $i.temp; awk '{print \$1\"\\t\"\$2\"\\t\"\$3\"\\t-\"\$4}' $i.temp > $i.minus ;cat $i.plus $i.minus | sort -k1,1 -k2,2n > $i.bedgraph; rm $i.minus $i.plus $i.temp $i.unique.bed12"; done

#convert bedgraphs to bigWigs
for i in $(find . -maxdepth 1 -name "*.bedgraph" ); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk '(\$4>0)' $i > $i.plus; awk '(\$4<0)' $i > $i.minus; /scratch/cgsb/gainetdinov/pipelines/bedGraphToBigWig $i.plus /scratch/cgsb/gainetdinov/pipelines/dm6/dm6.46.59.genome $i.plus.bigWig; /scratch/cgsb/gainetdinov/pipelines/bedGraphToBigWig $i.minus /scratch/cgsb/gainetdinov/pipelines/dm6/dm6.46.59.genome $i.minus.bigWig; rm $i.plus $i.minus"; done

#STRINGTIE quantify
module load stringtie/2.1.6
for i in $(find . -maxdepth 1 -name "*.x_rRNA.fq.1.gz.allmappers.sorted.bam"); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_64G_4h.sbatch "stringtie $i --rf -b $i.ctab_dm6be -p 8 -G /scratch/ig2486/lai/genomes/dmel/dm6.46.59_n_bookend.gtf -A $i.gene_abund.tab_dm6be -e"; done
gawk 'BEGIN{FS=OFS="\t"}(FNR>1){name=substr(FILENAME,1,index(FILENAME,"x_rRNA")-1); a[$1"_"$2][name]=$9; a["reference"][name]=10}END{printf "name";for (i in a["reference"]){printf "\t"i};printf("\n");for (r in a){printf r; for (f in a["reference"]){if ((a[r][f]=="0")||(a[r][f]=="")){printf "\t0.1"}else{printf "\t"a[r][f]}};printf ("\n")}}' *.gene_abund.tab_dm6be  | awk '($1!="reference")' > alldm6be_genes.stringtie.xls


#DESeq2: HTSeq quantify
module load htseq/0.13.5
for i in $(find . -maxdepth 1 -name "*.x_rRNA.fq.1.gz.allmappers.sorted.bam"); do i=${i:2};  /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_24h.sbatch "htseq-count -f bam -r pos -s reverse -t exon -i gene_id -m union $i /scratch/ig2486/lai/genomes/dmel/dm6.46.59_n_bookend.gtf > $i.sortedbynameGENE.htseq"; done

awk 'BEGIN{FS=OFS="\t"}(FNR==NR){names[$1]=$2}(FNR<NR)&&($1!~/__/){if(names[$1]!="."){$1=$1"_"names[$1]}; print > FILENAME".names"}(FNR<NR)&&($1~/__/){print > FILENAME".names"}' /scratch/ig2486/lai/genomes/dmel/dm6.46.59_n_bookend.gtf.gtn *.htseq
