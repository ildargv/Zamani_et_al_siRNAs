#download Venkei_et_al
module load sra-tools/2.10.9
while read line; do   
    fasterq-dump --split-3 --outdir . $line 
done < Venkei_et_al.txt

#unzip in folders (e.g., AVITI)
for i in $(find -name "*.gz"); do echo $i; mv $i .; done
for i in $(ls *.gz); do echo $i; /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch  "gzip -dk $i"; done

#reformat UMIs
for i in `find . -maxdepth 1 -name "DEG*_R1.fastq"`; do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_64G_4h.sbatch "awk 'BEGIN{FS=OFS=\"\\t\"}(FNR%4==1)&&(FNR==NR){total++;name=\$1;getline;if((index(\$1,\"N\")==0)&&(((substr(\$1,4,3)==\"ATC\")&&(substr(\$1,10,3)==\"AGT\"))||((substr(\$1,4,3)==\"CGA\")&&(substr(\$1,10,3)==\"TAC\")))){umi++;a[FNR-1]=1;
print name > FILENAME\".rfmtd.fq\"; print substr(\$1,16)> FILENAME\".rfmtd.fq\"; getline; print > FILENAME\".rfmtd.fq\"; getline; print substr(\$1,16)> FILENAME\".rfmtd.fq\"}}(FNR<NR)&&(a[FNR]==1)&&(FNR%4==1){print \$1 > FILENAME\".rfmtd.fq\"; getline; print > FILENAME\".rfmtd.fq\"; getline; print > FILENAME\".rfmtd.fq\";getline;print > FILENAME\".rfmtd.fq\"}END{print FILENAME \"\\t\"total \"\\t\"umi > FILENAME\".umi\"}' $i ${i/_R1./_R2.}"; done
cat *umi > umi.xls

#reformat UMIs:novaseq
for i in `find . -maxdepth 1 -name "*_R1_*.fastq"`; do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_512G_24h.sbatch "awk 'BEGIN{FS=OFS=\"\\t\"}(FNR%4==1)&&(FNR==NR){total++;name=\$1;getline;if((index(\$1,\"N\")==0)&&(((substr(\$1,4,3)==\"ATC\")&&(substr(\$1,10,3)==\"AGT\"))||((substr(\$1,4,3)==\"CGA\")&&(substr(\$1,10,3)==\"TAC\")))){final++;a[FNR-1]=1;
print name > FILENAME\".rfmtd.fq\"; print substr(\$1,16)> FILENAME\".rfmtd.fq\"; getline; print > FILENAME\".rfmtd.fq\"; getline; print substr(\$1,16)> FILENAME\".rfmtd.fq\"}}(FNR<NR)&&(a[FNR]==1)&&(FNR%4==1){print \$1 > FILENAME\".rfmtd.fq\"; getline; print > FILENAME\".rfmtd.fq\"; getline; print > FILENAME\".rfmtd.fq\";getline;print > FILENAME\".rfmtd.fq\"}END{print FILENAME\"\\t\"total\"\\t\"final > FILENAME\".umi\"}' $i ${i/_R1_/_R2_}"; done



#trim Illumina adapters SMALLRNA
module load cutadapt/3.1
for i in $(ls DEG*_R1.fastq.rfmtd.fq); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_64G_24h.sbatch "cutadapt -a TGGAATTCTCGGGTGCCAAGG -A GATCGTCGGACTGTAGAACTC -m 30 --pair-filter=any -j 40 --overlap 4 -o ${i/_R1.fastq.rfmtd.fq/_R1.fastq.rfmtd.trmd.fq.gz} -p ${i/_R1.fastq.rfmtd.fq/_R2.fastq.rfmtd.trmd.fq.gz} $i ${i/_R1.fastq.rfmtd.fq/_R2.fastq.rfmtd.fq} 1> $i.txt"; done

#trim Illumina adapters SMALLRNA:novaseq
module load cutadapt/3.1
for i in $(ls *_R1_*.fastq.rfmtd.fq); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_64G_24h.sbatch "cutadapt -a TGGAATTCTCGGGTGCCAAGG -A GATCGTCGGACTGTAGAACTC -m 30 --pair-filter=any -j 40 --overlap 4 -o ${i/_R1_001.fastq.rfmtd.fq/_R1.fastq.rfmtd.trmd.fq.gz} -p ${i/_R1_001.fastq.rfmtd.fq/_R2.fastq.rfmtd.trmd.fq.gz} $i ${i/_R1_001.fastq.rfmtd.fq/_R2_001.fastq.rfmtd.fq} 1> $i.txt"; done

#stats after trimming
awk 'BEGIN{FS="\ "}($0~/Total\ read\ pairs\ processed/){total=$NF}($0~/Pairs\ written/){print FILENAME"\t"total"\t"$(NF-1)}' *.txt > trmd.xls

#conform aviti to nextseq2000 by trimming reads to 106nt + 106nt and taking every second read
#for i in `find . -maxdepth 1 -name "*.reformated"`; do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch " awk 'BEGIN{FS=OFS=\"\\t\"}(FNR%8==1){print;getline;print substr(\$1,1,106);getline;print; getline;print substr(\$1,1,106)}' $i > $i.trmd"; done


#filter out rRNA reads
module load bowtie2/2.4.4
for file in $(ls *_R1.fastq.rfmtd.trmd.fq.gz); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_24h.sbatch "bowtie2 -x /scratch/cgsb/gainetdinov/pipelines/dm6/dm6_rRNA -1 $file -2 ${file/_R1.fastq.rfmtd.trmd.fq.gz/_R2.fastq.rfmtd.trmd.fq.gz} --very-fast -k 1 --no-mixed --no-discordant --un-conc-gz ${file/_R1.fastq.rfmtd.trmd.fq.gz/}.x_rRNA.fq.gz -S /dev/null 2> ${file/_R1.fastq.rfmtd.trmd.fq.gz/}.x_rRNA.log"; done

awk 'BEGIN{FS="\ "}($0~/were\ paired/){total=$1}($0~/aligned\ concordantly\ 0\ times/){print FILENAME"\t"total"\t"$1"\t"$1/total}' *.x_rRNA.log > rRNA.xls


#align with STAR ONLY UNIQUE MAPPERS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#create STAR index of the genome
module load star/intel/2.7.11a

~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

#mm10 deg parameters (with multimappers)
# module swap intel/19.1.2 intel/2023.1.0
# module load star/intel/2.7.11a
# for file in $(find . -maxdepth 1 -name "DEG_UMI_??_*.x_rRNA.fq.1.gz"); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_64G_4h.sbatch "STAR \
# --runMode alignReads \
# --limitOutSAMoneReadBytes 10000000 \
# --readFilesCommand zcat \
# --genomeDir /scratch/cgsb/gainetdinov/pipelines/mm10/mm10_STARindex \
# --readFilesIn $file ${file/.x_rRNA.fq.1.gz/.x_rRNA.fq.2.gz} \
# --runThreadN 8 \
# --alignEndsType Extend5pOfRead1 \
# --alignSJoverhangMin 8 \
# --alignSJDBoverhangMin 1 \
# --alignIntronMax 0 \
# --alignIntronMin 20 \
# --outFilterType BySJout \
# --outFilterMultimapNmax -1 \
# --outFilterMismatchNmax 999 \
# --outFilterMismatchNoverReadLmax 0.05 \
# --outFilterIntronMotifs None \
# --genomeLoad NoSharedMemory \
# --outFileNamePrefix $file.deg_allmappers. \
# --outSAMunmapped None \
# --outReadsUnmapped None \
# --outSJfilterReads Unique \
# --chimSegmentMin 0 2>&1 1> $file.STARlog.txt"; done

#mm10 deg parameters (uniq no softclipping of 5'end)
# module swap intel/19.1.2 intel/2023.1.0
# module load star/intel/2.7.11a
# for file in $(find . -maxdepth 1 -name "DEG_UMI_??_*.x_rRNA.fq.1.gz"); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_64G_24h.sbatch "STAR \
# --runMode alignReads \
# --limitOutSAMoneReadBytes 10000000 \
# --readFilesCommand zcat \
# --genomeDir /scratch/cgsb/gainetdinov/pipelines/mm10/mm10_STARindex \
# --readFilesIn $file ${file/.x_rRNA.fq.1.gz/.x_rRNA.fq.2.gz} \
# --runThreadN 8 \
# --outFilterMultimapNmax 1 \
# --outFilterIntronMotifs None \
# --outFileNamePrefix $file.uniq_nos. \
# --alignEndsType Extend5pOfRead1 \
# --alignSJoverhangMin 8 \
# --alignSJDBoverhangMin 1 \
# --alignIntronMax 0 \
# --alignIntronMin 20 \
# --outFilterType BySJout \
# --outFilterMismatchNmax 999 \
# --outFilterMismatchNoverReadLmax 0.05 \
# --genomeLoad NoSharedMemory \
# --outSAMunmapped None \
# --outReadsUnmapped None \
# --outSJfilterReads Unique \
# --chimSegmentMin 0 2>&1 1> $file.uniq_nos.STARlog.txt"; done

#dm6 deg parameters (uniq no softclipping of 5'end)
#first split by 25 mln reads per file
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


#dm6 deg parameters (all mappers no softclipping of 5'end)
#first split by 25 mln reads per file
module swap intel/19.1.2 intel/2023.1.0
module load star/intel/2.7.11a
for file in $(find . -maxdepth 1 -name "*.x_rRNA.fq.1.gz"); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_24h.sbatch "STAR \
--runMode alignReads \
--limitOutSAMoneReadBytes 10000000 \
--readFilesCommand zcat \
--genomeDir /scratch/ig2486/lai/genomes/dmel/dm6.46.59_n_bookend_STAR \
--readFilesIn $file ${file/.x_rRNA.fq.1.gz/.x_rRNA.fq.2.gz} \
--runThreadN 8 \
--outFileNamePrefix $file.all_nos. \
--alignEndsType Extend5pOfRead1 \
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
--outSAMunmapped None \
--outReadsUnmapped None \
--outSJfilterReads Unique \
--chimSegmentMin 0 2>&1 1> $file.all_nos.STARlog.txt"; done


#stats after alignment
awk '($0~/Number of input reads/){input_reads=$NF}($0~/Uniquely mapped reads number/){uniq_reads=$NF}($0~/Number of reads mapped to too many loci/){multi_reads=$NF;print FILENAME"\t"input_reads"\t"uniq_reads"\t"multi_reads"\t"input_reads-uniq_reads-multi_reads}' *.Log.final.out > STAR.stats.xls

#merge split sams
for i in $(find . -name "*.x_rRNA.fq.1.gz.xx.0000.gz.uniq_nos.Aligned.out.sam"); do echo $i; first=${i%.xx.0000.*}; last=${i#*.xx.0000.}; cat $first.*.$last | awk '(NR<=11){print}(NR>11)&&(substr($1,1,1)!="@"){print}' >  $first.merged.$last; done


#Keep only concordantly aligned, check for soft-clipped, and convert sam to sorted.bam
#module swap intel/2023.1.0 intel/19.1.2
#module load samtools/intel/1.14
#for file in $(find . -maxdepth 1 -name "*.Aligned.out.sam"); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_64G_24h.sbatch "samtools view -@ 8 -h -f0x2 $file | awk 'BEGIN{FS=OFS=\"\\t\"}{if(substr(\$1,1,1)==\"@\"){print}else{if(\$2==163){tmp=\$0;getline;if(substr(\$6,length(\$6),1)==\"M\"){print tmp; print}};if(\$2==99){if((substr(\$6,2,1)!=\"S\")&&(substr(\$6,3,1)!=\"S\")){print; getline; print}}}}' | samtools view -@ 8 -f0x2 -b - | samtools sort -@ 8 - -T $file.tmp -o ${file/.Aligned.out.sam/}.sorted.bam; samtools index ${file/.Aligned.out.sam/}.sorted.bam"; done

#Keep only concordantly aligned and convert sam to sorted.bam
module load samtools/intel/1.14
for file in $(find . -maxdepth 1 -name "*.Aligned.out.sam"); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_64G_24h.sbatch "samtools view -@ 8 -b -f0x2 $file | samtools sort -@ 8 - -T $file.tmp -o ${file/.Aligned.out.sam/}.sorted.bam; samtools index ${file/.Aligned.out.sam/}.sorted.bam"; done

#get bed12 from bam
module load samtools/intel/1.14
module load bedtools/intel/2.29.2
for file in $(find . -maxdepth 1 -name "*.uniq_nos.sorted.bam"); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_64G_24h.sbatch "samtools view -huf0x40 $file > $file.tmp; bedtools bamtobed -bed12 -tag NH -i $file.tmp | awk 'BEGIN{FS=OFS=\"\\t\"}(\$5==1){\$4=1;print}' > $file.bed12; rm $file.tmp"; done

module load samtools/intel/1.14
module load bedtools/intel/2.29.2
for file in $(find . -maxdepth 1 -name "*.all_nos.sorted.bam"); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_64G_24h.sbatch "samtools view -huf0x40 $file > $file.tmp; bedtools bamtobed -bed12 -tag NH -i $file.tmp | awk 'BEGIN{FS=OFS=\"\\t\"}{\$4=\$5;print}' > $file.bed12; rm $file.tmp"; done

#collapse 5ends and apportion
for i in $(find . -maxdepth 1  -name "*.all_nos.sorted.bam.bed12"); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_64G_4h.sbatch "awk '{if (\$6==\"+\"){aplus[\$1,\$2]+=1/\$5}else{aminus[\$1,\$3]+=1/\$5}}END{for (ij in aplus) {split(ij,indices,SUBSEP);
 i=indices[1];
 j=indices[2]; print i\"\\t\"j\"\\t\"j+1\"\\t\"aplus[i,j]\"\\tna\\t+\"};for (ij in aminus) {split(ij,indices,SUBSEP);
 i=indices[1];
 j=indices[2]; print i\"\\t\"j-1\"\\t\"j\"\\t\"aminus[i,j]\"\\tna\\t-\"}}' $i > $i.app.1"; done
#collapse 5ends, no apportioning
for i in $(find . -maxdepth 1  -name "*.bed12"); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_64G_4h.sbatch "awk '{if (\$6==\"+\"){aplus[\$1,\$2]++}else{aminus[\$1,\$3]++}}END{for (ij in aplus) {split(ij,indices,SUBSEP);
 i=indices[1];
 j=indices[2]; print i\"\\t\"j\"\\t\"j+1\"\\t\"aplus[i,j]\"\\tna\\t+\"};for (ij in aminus) {split(ij,indices,SUBSEP);
 i=indices[1];
 j=indices[2]; print i\"\\t\"j-1\"\\t\"j\"\\t\"aminus[i,j]\"\\tna\\t-\"}}' $i > $i.1"; done


#make rpm 
for i in $(find . -name "*.1"); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_64G_4h.sbatch "awk '{a[FNR]=\$0; total+=\$4; num=FNR}END{for (i=1;i<=num;i++){split (a[i],b,\"\\t\");print b[1]\"\\t\"b[2]\"\\t\"b[3]\"\\t\"1000000*b[4]/total\"\\t\"b[4]\"\\t\"b[6]}}' $i > $i.rpm"; done

#make bedgraph for all 5'ends
for i in $(find . -maxdepth 1 -name "*.rpm"); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk 'BEGIN{FS=OFS=\"\\t\"}(\$6==\"+\"){print \$1\"\\t\"\$2\"\\t\"\$3\"\\t\"\$4}(\$6==\"-\"){print \$1\"\\t\"\$2\"\\t\"\$3\"\\t-\"\$4}' $i > $i.bedgraph"; done

#convert bedgraphs to bigWig
for i in $(find . -maxdepth 1 -name "*.bedgraph"); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "sort -k1,1 -k2,2n $i > $i.srt; awk '(\$4>0)' $i.srt > $i.plus; awk '(\$4<0)' $i.srt > $i.minus; /scratch/cgsb/gainetdinov/pipelines/bedGraphToBigWig $i.plus /scratch/ig2486/lai/genomes/dmel/dm6.46.59.genome $i.plus.bigWig; /scratch/cgsb/gainetdinov/pipelines/bedGraphToBigWig $i.minus /scratch/ig2486/lai/genomes/dmel/dm6.46.59.genome $i.minus.bigWig; rm $i.plus $i.minus; rm $i.srt"; done

#aviti: all apportioned; create all 4 combinations of 2 het vs 2 mut reps
for i in $(ls *dcr2_het*.all_nos.sorted.bam.bed12.app.1.rpm); do si=${i:8}; si=${si%%.x_rRNA*}; for j in $(ls *dcr2_mut*.all_nos.sorted.bam.bed12.app.1.rpm); do sj=${j:8}; sj=${sj%%.x_rRNA*}; /scratch/cgsb/gainetdinov/pipelines/ms_slurm_64G_4h.sbatch "awk '(FNR==NR){mutrpm[\$1,\$6,\$2]=\$4;mutcount[\$1,\$6,\$2]=\$5;mutcoord[\$1,\$6,\$2]=\$1\"\\t\"\$2\"\\t\"\$3;mutstrand[\$1,\$6,\$2]=\$6}(FNR<NR){if(mutrpm[\$1,\$6,\$2]==\"\"){print \$1\"\\t\"\$2\"\\t\"\$3\"\\t\"\$4\",0\\t\"\$5\",0\\t\"\$6}else{print \$1\"\\t\"\$2\"\\t\"\$3\"\\t\"\$4\",\"mutrpm[\$1,\$6,\$2]\"\\t\"\$5\",\"mutcount[\$1,\$6,\$2]\"\\t\"\$6}}' $j $i > $si.$sj.all_app.m"; done; done

#aviti: all unapportioned; create all 4 combinations of 2 het vs 2 mut reps
for i in $(ls *dcr2_het*.all_nos.sorted.bam.bed12.1.rpm); do si=${i:8}; si=${si%%.x_rRNA*}; for j in $(ls *dcr2_mut*.all_nos.sorted.bam.bed12.1.rpm); do sj=${j:8}; sj=${sj%%.x_rRNA*}; /scratch/cgsb/gainetdinov/pipelines/ms_slurm_64G_4h.sbatch "awk '(FNR==NR){mutrpm[\$1,\$6,\$2]=\$4;mutcount[\$1,\$6,\$2]=\$5;mutcoord[\$1,\$6,\$2]=\$1\"\\t\"\$2\"\\t\"\$3;mutstrand[\$1,\$6,\$2]=\$6}(FNR<NR){if(mutrpm[\$1,\$6,\$2]==\"\"){print \$1\"\\t\"\$2\"\\t\"\$3\"\\t\"\$4\",0\\t\"\$5\",0\\t\"\$6}else{print \$1\"\\t\"\$2\"\\t\"\$3\"\\t\"\$4\",\"mutrpm[\$1,\$6,\$2]\"\\t\"\$5\",\"mutcount[\$1,\$6,\$2]\"\\t\"\$6}}' $j $i > $si.$sj.all.m"; done; done

#aviti: uniq; create all 4 combinations of 2 het vs 2 mut reps
for i in $(ls *dcr2_het*.uniq_nos.sorted.bam.bed12.1.rpm); do si=${i%%.x_rRNA*}; for j in $(ls *dcr2_mut*.uniq_nos.sorted.bam.bed12.1.rpm); do sj=${j%%.x_rRNA*}; /scratch/cgsb/gainetdinov/pipelines/ms_slurm_64G_4h.sbatch "awk '(FNR==NR){mutrpm[\$1,\$6,\$2]=\$4;mutcount[\$1,\$6,\$2]=\$5;mutcoord[\$1,\$6,\$2]=\$1\"\\t\"\$2\"\\t\"\$3;mutstrand[\$1,\$6,\$2]=\$6}(FNR<NR){if(mutrpm[\$1,\$6,\$2]==\"\"){print \$1\"\\t\"\$2\"\\t\"\$3\"\\t\"\$4\",0\\t\"\$5\",0\\t\"\$6}else{print \$1\"\\t\"\$2\"\\t\"\$3\"\\t\"\$4\",\"mutrpm[\$1,\$6,\$2]\"\\t\"\$5\",\"mutcount[\$1,\$6,\$2]\"\\t\"\$6}}' $j $i > $si.$sj.m"; done; done

#novaseq: create all 12 combinations of 4 het vs 3 mut reps
for i in $(ls OOK-6.*.rpm OOK-8.*.rpm OOK-9.*.rpm OOK-10.*.rpm); do si=${i:2}; si=${si%%.x_rRNA*}; for j in $(ls OOK-1.*.rpm OOK-2.*.rpm OOK-7.*.rpm); do sj=${j:2}; sj=${sj%%.x_rRNA*}; /scratch/cgsb/gainetdinov/pipelines/ms_slurm_64G_4h.sbatch "awk '(FNR==NR){mutrpm[\$1,\$6,\$2]=\$4;mutcount[\$1,\$6,\$2]=\$5;mutcoord[\$1,\$6,\$2]=\$1\"\\t\"\$2\"\\t\"\$3;mutstrand[\$1,\$6,\$2]=\$6}(FNR<NR){if(mutrpm[\$1,\$6,\$2]==\"\"){print \$1\"\\t\"\$2\"\\t\"\$3\"\\t\"\$4\",0\\t\"\$5\",0\\t\"\$6}else{print \$1\"\\t\"\$2\"\\t\"\$3\"\\t\"\$4\",\"mutrpm[\$1,\$6,\$2]\"\\t\"\$5\",\"mutcount[\$1,\$6,\$2]\"\\t\"\$6}}' $j $i > $si.$sj.m"; done; done

#filter at 1 reads in WT to speed up downstream steps
for i in $(find . -name "*.m"); do si=${i//DEG_UMI_dcr2_/}; /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk '(FS=OFS=\"\\t\"){split (\$5,a,\",\");if((a[1])>=1){split (\$4,a,\",\");if(a[1]==0){\$4=15}else{if(a[2]==0){\$4=-15}else {\$4=log(a[2]/a[1])/log(2)}}; \$5=\$5\",\"a[1]\",\"a[2]; print}}' $i > $si.1.d"; done

#filter at 5 reads in WT to speed up downstream steps
for i in $(find . -name "*.m"); do si=${i//DEG_UMI_dcr2_/}; /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk '(FS=OFS=\"\\t\"){split (\$5,a,\",\");if((a[1])>=5){split (\$4,a,\",\");if(a[1]==0){\$4=15}else{if(a[2]==0){\$4=-15}else {\$4=log(a[2]/a[1])/log(2)}}; \$5=\$5\",\"a[1]\",\"a[2]; print}}' $i > $si.5.d"; done

#filter at 10 reads in WT to speed up downstream steps
for i in $(find . -name "*.m"); do si=${i//DEG_UMI_dcr2_/}; /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk '(FS=OFS=\"\\t\"){split (\$5,a,\",\");if((a[1])>=10){split (\$4,a,\",\");if(a[1]==0){\$4=15}else{if(a[2]==0){\$4=-15}else {\$4=log(a[2]/a[1])/log(2)}}; \$5=\$5\",\"a[1]\",\"a[2]; print}}' $i > $si.10.d"; done

#filter at 20 reads in WT to speed up downstream steps
for i in $(find . -name "*.m"); do si=${i//DEG_UMI_dcr2_/}; /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk '(FS=OFS=\"\\t\"){split (\$5,a,\",\");if((a[1])>=20){split (\$4,a,\",\");if(a[1]==0){\$4=15}else{if(a[2]==0){\$4=-15}else {\$4=log(a[2]/a[1])/log(2)}}; \$5=\$5\",\"a[1]\",\"a[2]; print}}' $i > $si.20.d"; done

#intersect with dmel_final_hprnas_cisnats_mirnas_tes_merged_bookend_genes.bed
module load bedtools/intel/2.29.2
for i in $(find . -name "*.d"); do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "bedtools intersect -wao -a $i -b dmel_final_hprnas_cisnats_mirnas_tes_merged_bookend_genes.bed > $i.a"; done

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
!9-revcomp genomeseq for -25+15
 
#get ppm at col 7 for .d
for i in $(find . -name "*.d"); do echo $i; awk '(FS=OFS="\t"){split ($5,a,","); print $0"\t"a[3]}' $i > $i.thr; done


#find g2-gX matches with siRNAs
for j in $(find . -maxdepth 1 -name "*.m.20.f.1tr"); do for i in $(find . -maxdepth 1 -name "dmel.2024.seq_1plus.10.dcr2.20mers.realbed2.annot_all.col.xls"); do si=${i:2}; for n in {11..19}; do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk -v n=$n 'BEGIN{FS=OFS=\"\\t\"}(FNR==NR){sirnan++;sirna[sirnan]=\$1\"\\t\"\$2\"\\t\"\$3\"\\t\"\$4\"\\t\"\$20\"\\t\"\$21;sirnaseq[sirnan]=\$1}
(FNR<NR){for (i=1;i<=sirnan;i++){if((substr(sirnaseq[i],2,n)==substr(\$9,7,n))&&(substr(sirnaseq[i],2+n,1)!=substr(\$9,7+n,1))){print \$0\"\\t\"sirna[i]}}}' $i $j > $j.$si.2.$n.ms"; done; done; done

#find gX-gY matches with siRNAs
for x in {3..5}; do for y in {12..18}; do if [ $(($x + $y)) -lt 22 ]; then for j in $(find . -maxdepth 1 -name "*.m.20.f.1tr"); do for i in $(find . -maxdepth 1 -name "dmel.2024.seq_1plus.10.dcr2.20mers.realbed2.annot_all.col.xls"); do si=${i:2}; /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_4h.sbatch "awk -v x=$x  -v y=$y 'BEGIN{FS=OFS=\"\\t\"}(FNR==NR){sirnan++;sirna[sirnan]=\$1\"\\t\"\$2\"\\t\"\$3\"\\t\"\$4\"\\t\"\$20\"\\t\"\$21;sirnaseq[sirnan]=\$1}
(FNR<NR){for (i=1;i<=sirnan;i++){if((substr(sirnaseq[i],x,y)==substr(\$9,5+x,y))&&(substr(sirnaseq[i],x-1,1)!=substr(\$9,5+x-1,1))&&(substr(sirnaseq[i],x+y,1)!=substr(\$9,5+x+y,1))){print \$0\"\\t\"sirna[i]}}}' $i $j > $j.$si.$x.$y.ms"; done; done; fi; done; done

#find MONOmismatch for g2-gX matches with siRNAs. NOTE that n is the last paired nt here
for j in $(find . -maxdepth 1 -name "*.m.20.f.1tr"); do for i in $(find . -maxdepth 1 -name "dmel.2024.seq_1plus.10.dcr2.20mers.realbed2.annot_all.col.xls"); do si=${i:2}; for n in {16..20}; do /scratch/cgsb/gainetdinov/pipelines/ms_slurm_8G_24h.sbatch "awk -v n=$n -v name=$j.$si 'BEGIN{FS=OFS=\"\\t\"}(FNR==NR){sirnan++;sirna[sirnan]=\$1\"\\t\"\$2\"\\t\"\$3\"\\t\"\$4\"\\t\"\$20\"\\t\"\$21;sirnaseq[sirnan]=\$1}(FNR<NR){for (i=1;i<=sirnan;i++){if((substr(sirnaseq[i],2,n-1)!=substr(\$9,7,n-1))&&(substr(sirnaseq[i],n+1,1)!=substr(\$9,5+n+1,1))){for (k=2;k<=n;k++){if(substr(sirnaseq[i],2,k-2)\".\"substr(sirnaseq[i],k+1,n-k)==substr(\$9,7,k-2)\".\"substr(\$9,6+k,n-k)){print \$0\"\\t\"sirna[i] > name\".2.\"n\".ms.\"k\".mm\"}}}}}' $i $j"; done; done; done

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
!9-revcomp genomeseq for -25+15
 10-siRNA sequence
 11-abundance, mean of 3reps in wt
 12-abundance, mean of 3reps in dcr2
 13-mapping locations
 14-annot_type
 15-annot_name

#filter self-targeting
for i in $(find . -maxdepth 1 -name "*.ms"); do echo $i; awk 'BEGIN{FS=OFS="\t"}{split($5,c,",");n=split($8,a,",");m=split($15,b,",");for (i=2;i<=n;i++){for (j=2;j<=m;j++){if((a[n]==b[j])&&(a[n]!=".")){next}}};print $0"\t"c[3]}' $i > $i.trans; done

#get fraction reduced
#for i in $(find . -maxdepth 1 -name "*.trans" -o -name "*.thr"); do echo $i; awk 'BEGIN{FS=OFS="\t"}($NF>0.1){d01++}($NF>0.1)&&($4<-1){d01_1++}($NF>0.1)&&($4<-2){d01_2++}($NF>0.1)&&($4<-3){d01_3++}($NF>0.5){d05++}($NF>0.5)&&($4<-1){d05_1++}($NF>0.5)&&($4<-2){d05_2++}($NF>0.5)&&($4<-3){d05_3++}($NF>1.0){d10++}($NF>1.0)&&($4<-1){d10_1++}($NF>1.0)&&($4<-2){d10_2++}($NF>1.0)&&($4<-3){d10_3++}END{if(d01>0){printf FILENAME"\t"d01_1/d01"\t"d01_2/d01"\t"d01_3/d01}else{printf FILENAME"\t"0"\t"0"\t"0};if(d05>0){printf "\t"d05_1/d05"\t"d05_2/d05"\t"d05_3/d05}else{printf "\t"0"\t"0"\t"0};if(d10>0){printf "\t"d10_1/d10"\t"d10_2/d10"\t"d10_3/d10}else{printf "\t"0"\t"0"\t"0}}' $i > $i.fr; done

for thr in -1 -2 -3; do for n in 11 12 13 14 15 17 19; do awk -v thr=$thr 'BEGIN{FS=OFS="\t"}($4<thr){ui=$1"\t"$2"\t"$6"\t"$10; deg_num[ui]++; deg[ui]=$4"\t"$5"\t"deg[ui]; deg_info[ui]=$0}END{for (d in deg_num){if (deg_num[d]==4){print deg[d] deg_info[d]}}}'  *.xls.2.$n.ms.trans > $n.$thr.txt; done; done
