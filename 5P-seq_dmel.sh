#unzip in folders (e.g., AVITI)
for i in $(find -name "*.gz"); do echo $i; mv $i .; done
for i in $(ls *.gz); do echo $i; /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch  "gzip -dk $i"; done

#reformat UMIs
for i in `find . -maxdepth 1 -name "*_R1_*.fastq"`; do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_512G_24h.sbatch "awk 'BEGIN{FS=OFS=\"\\t\"}(FNR%4==1)&&(FNR==NR){total++;name=\$1;getline;if((index(\$1,\"N\")==0)&&(((substr(\$1,4,3)==\"ATC\")&&(substr(\$1,10,3)==\"AGT\"))||((substr(\$1,4,3)==\"CGA\")&&(substr(\$1,10,3)==\"TAC\")))){final++;a[FNR-1]=1;
print name > FILENAME\".rfmtd.fq\"; print substr(\$1,16)> FILENAME\".rfmtd.fq\"; getline; print > FILENAME\".rfmtd.fq\"; getline; print substr(\$1,16)> FILENAME\".rfmtd.fq\"}}(FNR<NR)&&(a[FNR]==1)&&(FNR%4==1){print \$1 > FILENAME\".rfmtd.fq\"; getline; print > FILENAME\".rfmtd.fq\"; getline; print > FILENAME\".rfmtd.fq\";getline;print > FILENAME\".rfmtd.fq\"}END{print FILENAME\"\\t\"total\"\\t\"final > FILENAME\".umi\"}' $i ${i/_R1_/_R2_}"; done

#trim Illumina adapters SMALLRNA
module load cutadapt/3.1
for i in $(ls *_R1_*.fastq.rfmtd.fq); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_64G_24h.sbatch "cutadapt -a TGGAATTCTCGGGTGCCAAGG -A GATCGTCGGACTGTAGAACTC -m 30 --pair-filter=any -j 40 --overlap 4 -o ${i/_R1_001.fastq.rfmtd.fq/_R1.fastq.rfmtd.trmd.fq.gz} -p ${i/_R1_001.fastq.rfmtd.fq/_R2.fastq.rfmtd.trmd.fq.gz} $i ${i/_R1_001.fastq.rfmtd.fq/_R2_001.fastq.rfmtd.fq} 1> $i.txt"; done

#stats after trimming
awk 'BEGIN{FS="\ "}($0~/Total\ read\ pairs\ processed/){total=$NF}($0~/Pairs\ written/){print FILENAME"\t"total"\t"$(NF-1)}' *.txt > trmd.xls

#filter out rRNA reads
module load bowtie2/2.4.4
for file in $(ls *_R1.fastq.rfmtd.trmd.fq.gz); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_24h.sbatch "bowtie2 -x /scratch/cgsb/gainetdinov/pipelines/dm6/dm6_rRNA -1 $file -2 ${file/_R1.fastq.rfmtd.trmd.fq.gz/_R2.fastq.rfmtd.trmd.fq.gz} --very-fast -k 1 --no-mixed --no-discordant --un-conc-gz ${file/_R1.fastq.rfmtd.trmd.fq.gz/}.x_rRNA.fq.gz -S /dev/null 2> ${file/_R1.fastq.rfmtd.trmd.fq.gz/}.x_rRNA.log"; done

#align with STAR ONLY UNIQUE MAPPERS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
module load star/intel/2.7.11a
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#dm6 deg parameters (uniq no softclipping of 5'end)

#first split by 25 mln reads per file for parallel computing
for i in $(find . -name "*.x_rRNA.fq.?.gz"); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_64G_24h.sbatch "zcat $i | split - -a 4 -d -l 100000000 --filter='gzip > \$FILE.gz' $i.xx." ; done 

module swap intel/19.1.2 intel/2023.1.0
module load star/intel/2.7.11a
for file in $(find . -maxdepth 1 -name "*.x_rRNA.fq.1.gz.xx.????.gz"); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_24h.sbatch "STAR \
--runMode alignReads \
--limitOutSAMoneReadBytes 10000000 \
--readFilesCommand zcat \
--genomeDir /scratch/ig2486/lai/genomes/dmel/dm6.46.59_n_bookend_STAR \
--readFilesIn $file ${file/.x_rRNA.fq.1.gz/.x_rRNA.fq.2.gz} \
--runThreadN 8 \
--outFileNamePrefix $file.uniq_nos. \
--alignEndsType Extend5pOfRead1 \
--alignSJoverhangMin 8 \
--alignSJDBoverhangMin 1 \
--alignIntronMax 0 \
--alignIntronMin 20 \
--outFilterType BySJout \
--outFilterMultimapNmax 1 \
--outFilterMismatchNmax 999 \
--outFilterMismatchNoverReadLmax 0.05 \
--outFilterIntronMotifs None \
--genomeLoad NoSharedMemory \
--outSAMunmapped None \
--outReadsUnmapped None \
--outSJfilterReads Unique \
--chimSegmentMin 0 2>&1 1> $file.uniq_nos.STARlog.txt"; done

#stats after alignment
awk '($0~/Number of input reads/){input_reads=$NF}($0~/Uniquely mapped reads number/){uniq_reads=$NF}($0~/Number of reads mapped to too many loci/){multi_reads=$NF;print FILENAME"\t"input_reads"\t"uniq_reads"\t"multi_reads"\t"input_reads-uniq_reads-multi_reads}' *.Log.final.out > STAR.stats.xls

#merge split sams
for i in $(find . -name "*.x_rRNA.fq.1.gz.xx.0000.gz.uniq_nos.Aligned.out.sam"); do echo $i; first=${i%.xx.0000.*}; last=${i#*.xx.0000.}; cat $first.*.$last | awk '(NR<=11){print}(NR>11)&&(substr($1,1,1)!="@"){print}' >  $first.merged.$last; done

#Keep only concordantly aligned and convert sam to sorted.bam
module load samtools/intel/1.14
for file in $(find . -maxdepth 1 -name "*.Aligned.out.sam"); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_64G_24h.sbatch "samtools view -@ 8 -b -f0x2 $file | samtools sort -@ 8 - -T $file.tmp -o ${file/.Aligned.out.sam/}.sorted.bam; samtools index ${file/.Aligned.out.sam/}.sorted.bam"; done

#get bed12 from bam
module load samtools/intel/1.14
module load bedtools/intel/2.29.2
for file in $(find . -maxdepth 1 -name "*.uniq_nos.sorted.bam"); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_64G_24h.sbatch "samtools view -huf0x40 $file > $file.tmp; bedtools bamtobed -bed12 -tag NH -i $file.tmp | awk 'BEGIN{FS=OFS=\"\\t\"}(\$5==1){\$4=1;print}' > $file.bed12; rm $file.tmp"; done

#collapse 5ends, no apportioning
for i in $(find . -maxdepth 1  -name "*.bed12"); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_64G_4h.sbatch "awk '{if (\$6==\"+\"){aplus[\$1,\$2]++}else{aminus[\$1,\$3]++}}END{for (ij in aplus) {split(ij,indices,SUBSEP);
 i=indices[1];
 j=indices[2]; print i\"\\t\"j\"\\t\"j+1\"\\t\"aplus[i,j]\"\\tna\\t+\"};for (ij in aminus) {split(ij,indices,SUBSEP);
 i=indices[1];
 j=indices[2]; print i\"\\t\"j-1\"\\t\"j\"\\t\"aminus[i,j]\"\\tna\\t-\"}}' $i > $i.1"; done

#make rpm (normalize to sequencing depth)
for i in $(find . -name "*.1"); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_64G_4h.sbatch "awk '{a[FNR]=\$0; total+=\$4; num=FNR}END{for (i=1;i<=num;i++){split (a[i],b,\"\\t\");print b[1]\"\\t\"b[2]\"\\t\"b[3]\"\\t\"1000000*b[4]/total\"\\t\"b[4]\"\\t\"b[6]}}' $i > $i.rpm"; done

#make bedgraph for all 5'ends
for i in $(find . -maxdepth 1 -name "*.rpm"); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk 'BEGIN{FS=OFS=\"\\t\"}(\$6==\"+\"){print \$1\"\\t\"\$2\"\\t\"\$3\"\\t\"\$4}(\$6==\"-\"){print \$1\"\\t\"\$2\"\\t\"\$3\"\\t-\"\$4}' $i > $i.bedgraph"; done

#convert bedgraphs to bigWig
for i in $(find . -maxdepth 1 -name "*.bedgraph"); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "sort -k1,1 -k2,2n $i > $i.srt; awk '(\$4>0)' $i.srt > $i.plus; awk '(\$4<0)' $i.srt > $i.minus; /scratch/cgsb/gainetdinov/pipelines/bedGraphToBigWig $i.plus /scratch/ig2486/lai/genomes/dmel/dm6.46.59.genome $i.plus.bigWig; /scratch/cgsb/gainetdinov/pipelines/bedGraphToBigWig $i.minus /scratch/ig2486/lai/genomes/dmel/dm6.46.59.genome $i.minus.bigWig; rm $i.plus $i.minus; rm $i.srt"; done

#novaseq: create all 12 combinations of 4 het vs 3 mut reps
for i in $(ls OOK-6.*.rpm OOK-8.*.rpm OOK-9.*.rpm OOK-10.*.rpm); do si=${i:2}; si=${si%%.x_rRNA*}; for j in $(ls OOK-1.*.rpm OOK-2.*.rpm OOK-7.*.rpm); do sj=${j:2}; sj=${sj%%.x_rRNA*}; /scratch/cgsb/gainetdinov/pipelines/ms_slurm_64G_4h.sbatch "awk '(FNR==NR){mutrpm[\$1,\$6,\$2]=\$4;mutcount[\$1,\$6,\$2]=\$5;mutcoord[\$1,\$6,\$2]=\$1\"\\t\"\$2\"\\t\"\$3;mutstrand[\$1,\$6,\$2]=\$6}(FNR<NR){if(mutrpm[\$1,\$6,\$2]==\"\"){print \$1\"\\t\"\$2\"\\t\"\$3\"\\t\"\$4\",0\\t\"\$5\",0\\t\"\$6}else{print \$1\"\\t\"\$2\"\\t\"\$3\"\\t\"\$4\",\"mutrpm[\$1,\$6,\$2]\"\\t\"\$5\",\"mutcount[\$1,\$6,\$2]\"\\t\"\$6}}' $j $i > $si.$sj.m"; done; done

#filter at 0.01ppm in WT
for i in $(find . -name "*.m"); do si=${i//DEG_UMI_dcr2_/}; /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk '(FS=OFS=\"\\t\"){split (\$5,a,\",\");if((a[1])>=5){split (\$4,a,\",\");if(a[1]==0){\$4=15}else{if(a[2]==0){\$4=-15}else {\$4=log(a[2]/a[1])/log(2)}}; \$5=\$5\",\"a[1]\",\"a[2]; print}}' $i > $si.d"; done

#intersect with annotations.bed
module load bedtools/intel/2.29.2
for i in $(find . -name "*.d"); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "bedtools intersect -wao -a $i -b annotations.bed > $i.a"; done

#collapse annot
for i in $(ls *.a); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk 'BEGIN{FS=OFS=\"\\t\"}{a[\$1,\$2,\$6]=a[\$1,\$2,\$6]\",\"\$10; b[\$1,\$2,\$6]=b[\$1,\$2,\$6]\",\"\$11; c[\$1,\$2,\$6]=\$1\"\\t\"\$2\"\\t\"\$3\"\\t\"\$4\"\\t\"\$5\"\\t\"\$6}END{for (i in a){print c[i]\"\\t\"a[i]\"\\t\"b[i]}}' $i > $i.col"; done

#get GENOMIC -25+15 sequence for REVERSED
for i in $(find . -name "*.a.col"); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk '(\$6==\"+\"){if((\$2-25)>=0){
print \$1\"\\t\"\$2-25\"\\t\"\$2+15\"\\t\"\$1\";\"\$2\";\"\$3\";\"\$4\";\"\$5\";\"\$6\";\"\$7\";\"\$8\";\\t\"\$5\"\\t-\"}}(\$6==\"-\"){if((\$3-15)>=0){
print \$1\"\\t\"\$3-15\"\\t\"\$3+25\"\\t\"\$1\";\"\$2\";\"\$3\";\"\$4\";\"\$5\";\"\$6\";\"\$7\";\"\$8\";\\t\"\$5\"\\t+\"}}' $i > $i.40" ; done

module load bedtools/intel/2.29.2
for i in $(find . -name "*.d.a.col.40"); do si=${i//.d.a.col.40/}; /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "bedtools getfasta -s -name -fi /scratch/ig2486/lai/genomes/dmel/dm6.46.59.fa -bed $i -fo $si.f"; done

#reformat OUTPUT by COLUMN
for i in $(find . -name "*.f"); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk 'BEGIN{FS=OFS=\"\\t\"}(FNR%2==1){split(substr(\$1,2),a,\";\");getline;print a[1]\"\\t\"a[2]\"\\t\"a[3]\"\\t\"a[4]\"\\t\"a[5]\"\\t\"a[6]\"\\t\"a[7]\"\\t\"a[8]\"\\t\"\$1}' $i > $i.1tr"; done

 1-chr
 2-start
 3-end
 4-log2change
 5-wt_count,mut_count,wt_ppm,mut_ppm
 6-strand
 7-annot_type
 8-annot_name 
 9-revcomp genomeseq for -25+15

#find g2-gX matches with siRNAs (see generation of 2024.seq_1plus.10.dcr2.20mers.realbed2.annot_all.col.xls in SmallRNA_pipelineSmallRNAseq_pipeline_dmel_srs_assign_n_annotate_siRNAs.sh)
for j in $(find . -maxdepth 1 -name "*.m.20.f.1tr"); do for i in $(find . -maxdepth 1 -name "dmel.2024.seq_1plus.10.dcr2.20mers.realbed2.annot_all.col.xls"); do si=${i:2}; for n in {11..19}; do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk -v n=$n 'BEGIN{FS=OFS=\"\\t\"}(FNR==NR){sirnan++;sirna[sirnan]=\$1\"\\t\"\$2\"\\t\"\$3\"\\t\"\$4\"\\t\"\$20\"\\t\"\$21;sirnaseq[sirnan]=\$1}
(FNR<NR){for (i=1;i<=sirnan;i++){if((substr(sirnaseq[i],2,n)==substr(\$9,7,n))&&(substr(sirnaseq[i],2+n,1)!=substr(\$9,7+n,1))){print \$0\"\\t\"sirna[i]}}}' $i $j > $j.$si.2.$n.ms"; done; done; done

#find gX-gY matches with siRNAs
for x in {3..5}; do for y in {12..18}; do if [ $(($x + $y)) -lt 22 ]; then for j in $(find . -maxdepth 1 -name "*.m.20.f.1tr"); do for i in $(find . -maxdepth 1 -name "dmel.2024.seq_1plus.10.dcr2.20mers.realbed2.annot_all.col.xls"); do si=${i:2}; /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk -v x=$x  -v y=$y 'BEGIN{FS=OFS=\"\\t\"}(FNR==NR){sirnan++;sirna[sirnan]=\$1\"\\t\"\$2\"\\t\"\$3\"\\t\"\$4\"\\t\"\$20\"\\t\"\$21;sirnaseq[sirnan]=\$1}
(FNR<NR){for (i=1;i<=sirnan;i++){if((substr(sirnaseq[i],x,y)==substr(\$9,5+x,y))&&(substr(sirnaseq[i],x-1,1)!=substr(\$9,5+x-1,1))&&(substr(sirnaseq[i],x+y,1)!=substr(\$9,5+x+y,1))){print \$0\"\\t\"sirna[i]}}}' $i $j > $j.$si.$x.$y.ms"; done; done; fi; done; done

#OUTPUT by COLUMN
1-9 deg
10-15 - siRNA
 
 1-chr
 2-start
 3-end
 4-log2change
 5-wt_count,mut_count,wt_ppm,mut_ppm
 6-strand
 7-annot_type
 8-annot_name 
 9-revcomp genomeseq for -25+15
 10-siRNA sequence
 11-abundance, mean of 3reps in wt
 12-abundance, mean of 3reps in dcr2
 13-mapping locations
 14-annot_type
 15-annot_name