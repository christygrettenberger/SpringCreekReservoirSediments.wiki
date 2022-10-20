### 16S rRNA sequences were processed in DADA2 1.14.1

Setup the data - load packages, read in files, name the samples.
```{r setup}
#install.packages("BiocManager")
#BiocManager::install("dada2")
library(dada2); packageVersion("dada2")
path <- "Trimmed" # you will need to change the path to match your folder names
fnFs <- sort(list.files(path, pattern="-R1-001.fastq", full.names = TRUE))
fnRs <- sort(list.files(path, pattern="-R2-001.fastq", full.names = TRUE))
sample.names <- sapply(strsplit(basename(fnFs), "_"), `[`, 1)
```
### Based on their quality profiles, forward reads were trimmed to 250 bp and reverse reads to 160 bp. Reads with Ns or more than two expected errors were removed. 

Look at read quality for forward reads to determine where to trim
```{r forward quality}
#plotQualityProfile(fnFs[1:2])
```
The quality looks pretty good. It doesn't start dropping until ~ 250 bp and even then it is pretty high quality.

Check the reverse 
```{r reverse quality}
#plotQualityProfile(fnRs[1:2])
```
The quality here drops off around 150 - 160 bp.

Now lets filter and trim based on this 
```{r filter trim}
filtFs <- file.path(path, "filtered", paste0(sample.names, "_F_filt.fastq.gz"))
filtRs <- file.path(path, "filtered", paste0(sample.names, "_R_filt.fastq.gz"))
names(filtFs) <- sample.names
names(filtRs) <- sample.names

out <- filterAndTrim(fnFs, filtFs, fnRs, filtRs, truncLen=c(250,160),
              maxN=0, maxEE=c(2,2), truncQ=2, rm.phix=TRUE,
              compress=TRUE, multithread=TRUE) 
#head(out)
```
Everything looks fine.

### Error rates for forward and reverse reads were modeled using the learnErrors command...

dada2 will learn the error rates and plot them.
```{r learn error rates}
errF <- learnErrors(filtFs, multithread=TRUE)
errR <- learnErrors(filtRs, multithread=TRUE)
#plotErrors(errF, nominalQ=TRUE)
```
The error rates look pretty good -- the dots match the black lines pretty well (and much better than the red lines).

###  ... and applied using the dada command to infer true sequence variants.

Apply the error rates to our sequences.
```{r apply error rates}
dadaFs <- dada(filtFs, err=errF, multithread=TRUE)
dadaRs <- dada(filtRs, err=errR, multithread=TRUE)
#dadaFs[[1]]
```
Okay, we have inferred 651 DSVs from 11558 input unique sequences (for forward sequences).

### Forward and reverse reads were merged using the mergePairs command to obtain the amplicon sequence variants (ASVs).

Now, let's merge the paired end sequences and take a look at them.
```{r merge sequence pairs}
mergers <- mergePairs(dadaFs, filtFs, dadaRs, filtRs, verbose=TRUE)
#head(mergers[[1]])
```
It looks like we have ~350-1700 unique sequence variants per sample. This will be reduced a bit when we remove long/short sequences and chimeras.

### ASVs that were shorter than 369 or longer than 374 bp were removed. 
 
now lets make a sequence table to examine our reads
```{r}
seqtab <- makeSequenceTable(mergers)
#dim(seqtab)
```
and look at the distribution of the sequence lenghts
```{r}
#table(nchar(getSequences(seqtab)))
```
We will remove the non-target length sequences (those shorter than 369 or longer than 374)
```{r}
seqtab2 <- seqtab[,nchar(colnames(seqtab)) %in% 369:374]
sum(seqtab2)/sum(seqtab)
```
This removed about 4.5% of the total sequences. 

### Chimeras were identified and removed using the removeBimeraDenovo command. 

Now remove chimeras.
```{r}
seqtab.nochim <- removeBimeraDenovo(seqtab2, method="consensus", multithread=TRUE, verbose=TRUE)
dim(seqtab.nochim)
```
This identified a lot of bimeras (11010), but this may not represent a large fraction of the community. Let's check.
```{r}
sum(seqtab.nochim)/sum(seqtab2)
```
These acccounted for a bit less than 5% of the community. This is pretty standard/fine. 

### Taxonomy was assigned to the remaining sequences using the assignTaxonomy command and the Silva non-redundant training set (v 138)

Now assign taxonomy using the most recent silva release (138)
```{r}
taxa <- assignTaxonomy(seqtab.nochim,"silva_nr_v138_train_set.fa.gz", multithread=FALSE) # you will need to edit this to point to your training set 
taxa.print <- taxa # Removing sequence rownames for display only
rownames(taxa.print) <- NULL
head(taxa.print)
```
now, handoff to phyloseq

```{r track reads}
getN <- function(x) sum(getUniques(x))
track <- cbind(out, sapply(dadaFs, getN), sapply(mergers, getN), rowSums(seqtab), rowSums(seqtab.nochim))
colnames(track) <- c("input", "filtered", "denoised", "merged", "tabled", "nonchim")
rownames(track) <- sample.names
head(track)
```

```{r}
#BiocManager::install("phyloseq")
library(phyloseq); packageVersion("phyloseq")
#install.packages("Biostrings")
library(Biostrings); packageVersion("Biostrings")
#install.packages("ggplot2")
library(ggplot2); packageVersion("ggplot2")
theme_set(theme_bw())
library("vegan")
library("ape")
#library("viridis")

```
### Sequences were aligned using the AlignSeqs command in the R package DECIPHER 2.22.0. Pairwise distances for the aligned sequences were computed using the dist.ml command in the R package phangorn 2.8.1. A neighbor-joining tree was constructed using the NJ command in phangorn, which implements the method created by Saitou and Nei. The likelihood of the phylogenetic tree was computed using the pml command, and the model parameters were optimized using the optim.pml command in phangorn.  

make a phylogenetic tree of the ASVs. First align with DECIPHER then build tree with Phangorn
```{r phylogenetic tree}
#BiocManager::install("DECIPHER")
library("DECIPHER"); packageVersion("DECIPHER")
#install.packages("phangorn")
library("phangorn"); packageVersion("phangorn")

seqs <- getSequences(seqtab.nochim)
names(seqs) <- seqs # This propagates to the tip labels of the tree
alignment <- AlignSeqs(DNAStringSet(seqs), anchor=NA,verbose=FALSE)

phang.align <- phyDat(as(alignment, "matrix"), type="DNA")
dm <- dist.ml(phang.align)
treeNJ <- NJ(dm) # Note, tip order != sequence order
fit = pml(treeNJ, data=phang.align) ## negative edges length changed to 0!

fitGTR <- update(fit, k=4, inv=0.2)
fitGTR <- optim.pml(fitGTR, model="GTR", optInv=TRUE, optGamma=TRUE,
                      rearrangement = "stochastic", control = pml.control(trace = 0))
detach("package:phangorn", unload=TRUE)
```
Okay, now adding the metadata file and some data re-organization to make this phyloseq friendly.
```{r make phyloseq}
new.names <- paste0("ASV", seq(ntaxa(ps))) # Define new names ASV1, ASV2, ...
seqs <- taxa_names(ps) # Store sequences
names(seqs) <- new.names # Make map from ASV1 to full sequence
taxa_names(ps) <- new.names # Rename to human-friendly format

samdf<-read.csv("../IronMountain_Meta.csv") # you will need to edit this to point to the right file
samples.out <- rownames(seqtab.nochim)
rownames(samdf) <- samples.out

ps <- phyloseq(otu_table(seqtab.nochim, taxa_are_rows=FALSE), 
               sample_data(samdf), 
               tax_table(taxa),
               phy_tree(fitGTR$tree))
new.names <- paste0("ASV", seq(ntaxa(ps))) # Define new names ASV1, ASV2, ...
seqs <- taxa_names(ps) # Store sequences
names(seqs) <- new.names # Make map from ASV1 to full sequence
taxa_names(ps) <- new.names # Rename to human-friendly format

```
### Samples with fewer than 1,000 sequences and sequences not classified as bacteria and those classified as chloroplasts or mitochondria were removed. 

remove samples with fewer than 1000 sequences, non-bacterial sequences, and chloroplast and mitochondrial sequences
```{r}
ps_large<- prune_samples(sample_sums(ps)>=1000, ps)
ps_bac<-subset_taxa(ps_large, Kingdom=="Bacteria")
ps_bacter<-subset_taxa(ps_bac, Order!="Chloroplast")
ps_bacteria<-subset_taxa(ps_bac, Family!="Mitochondria")
```
### The minimum, maximum, and median number of reads per sample was calculated using the summarize.phyloseq command in the R package microbiome 1.17.41

and summarize the data
```{r}
#install.packages("remotes")
#remotes::install_github("microbiome/microbiome")
library("microbiome"); packageVersion("microbiome")
summarize_phyloseq(ps_bacteria)
```
### Sequence counts were transformed to relative abundance.

normalize samples based on relative abundance
```{r normalize}
ps_relabund <- transform_sample_counts(ps_bacteria, function(otu) otu/sum(otu))
```

### Samples were clustered into groups of communities (metacommunities), allowing 2-10 metacommunities using Dirichlet Multinomial Mixtures (DMM) using the dmn command in the DirichletMultinomial 1.36.0 package for R.

```{r DMM}
#BiocManager::install("DirichletMultinomial")
library("DirichletMultinomial"); packageVersion("DirichletMultinomial")

ps_bacteria_otu <- as.matrix(ps_bacteria@otu_table)

dmn_subsurface_2_5 <- dmn(ps_bacteria_otu, 2:10, verbose = TRUE, seed = runif(1, 0, .Machine$integer.max))
dmn_all_2_5 <- dmn(ps_bacteria_otu, 2:10, verbose = TRUE, seed = runif(1, 0, .Machine$integer.max))

```

```{r adonis}
#install_github("GuillemSalazar/EcolUtils")
library("EcolUtils")

rel_frame = as(sample_data(ps_relabund), "data.frame")
rel_frame$RelClass <- as.factor(rel_frame$RelClass)
rel_frame$RelDepth <- rel_frame$RelDepth

d = phyloseq::distance(ps_relabund, "bray")
adonis_diri = adonis.pair(d, rel_frame$RelClass)
```
now let's visualize that in context of the core's elevation and the depth into the core.
```{r core plot}
pdf("Coreplot_A.pdf")
ggplot(rel_frame, aes( x=(Core*-1), y=RelDepth,col=RelClass))  +  
  geom_point(stat="identity", shape=15) + 
  scale_color_manual (values=c("darkorange3","darkgrey")) + 
  xlab("Elevation") + 
  ylab ("Depth Relative to Lake Level") 
dev.off()

pdf("Coreplot_B.pdf")
ggplot(rel_frame, aes( x=(Core*-1), y=(Depth*-1),col=RelClass))  +  
  geom_point(stat="identity", shape=15) + 
  scale_color_manual (values=c("darkorange3","darkgrey")) + 
  xlab("Elevation") + 
  ylab ("Depth in Core") 
dev.off()
```


```{r simper}
ps_genus <- tax_glom(ps_relabund, taxrank="Genus")
genus_frame = as(sample_data(ps_genus), "data.frame")
genus_frame$RelClass <- as.factor(genus_frame$RelClass)


OTUs = as(otu_table(ps_genus), "matrix")
if(taxa_are_rows(ps_genus)){OTUs <- t(OTUs)}
OTUs = as.data.frame(OTUs)
one_two_simper <- simper(OTUs, ps_genus@sam_data$RelClass, permutations = 100)
one_two_simper_frame<-as.data.frame(one_two_simper$one_two)
relevantone_two_simper<-subset(one_two_simper_frame,  one_two_simper_frame$average > 0.009999999999 &one_two_simper_frame$p < 0.050)
```


```{r differing genera}
relevantone_two_simper
View(ps_genus@tax_table@.Data) # pull up taxa so we can make phyloseq objects

ps_ASV1<-subset_taxa(ps_genus, Genus="TPD-58")
ps_ASV3<-subset_taxa(ps_genus, Genus="Sideroxydans")
ps_ASV11<-subset_taxa(ps_genus, Genus="Spirochaeta")
ps_ASV12<-subset_taxa(ps_genus, Genus="Thermoanaerobaculum")
ps_ASV21<-subset_taxa(ps_genus, Genus="Sulfuriferula")
ps_ASV24<-subset_taxa(ps_genus, Genus="Syntrophus")
ps_ASV351<-subset_taxa(ps_genus, Genus="Candidatus_Omnitrophus")

ps_simper <- merge_phyloseq(ps_ASV1, ps_ASV3, ps_ASV11, ps_ASV12, ps_ASV21, ps_ASV24, ps_ASV351)
```
now plot it up - first we need to calculate the mean and SE
```{r simper mean and SE}
library(plyr); packageVersion("plyr")

OTU1 = as(otu_table(ps_genus), "matrix") 
if(taxa_are_rows(ps_ASV1)){OTU1 <- t(OTU1)}

simper_relevant_df = as.data.frame(OTU1)

simper_relevant_df$name <-ps_simper@sam_data$Name
simper_relevant_df$corealpha <-ps_simper@sam_data$Core_alpha
simper_relevant_df$depth <-ps_simper@sam_data$Depth
simper_relevant_df$reldepth <-ps_simper@sam_data$RelDepth
simper_relevant_df$class <-ps_simper@sam_data$Class
simper_relevant_df$relclass <-ps_simper@sam_data$RelClass # from DMM 

simper_relevant_mean<-ddply(simper_relevant_df,c( "relclass"),summarise,
                N=sum(!is.na(ASV1)),
                ASV1=mean(ASV1,na.rm=TRUE),

                ASV3=mean(ASV3,na.rm=TRUE),

                ASV11=mean(ASV11,na.rm=TRUE),

                ASV12=mean(ASV12,na.rm=TRUE),

                ASV21=mean(ASV21,na.rm=TRUE),

                ASV23=mean(ASV24,na.rm=TRUE),

                ASV351=mean(ASV351,na.rm=TRUE)) 

simper_relevant_SE<-ddply(simper_relevant_df,c( "relclass"),summarise,
                N=sum(!is.na(ASV1)),
                ASV1=sd(ASV1,na.rm=TRUE)/sqrt(N),
                
                ASV3=sd(ASV3,na.rm=TRUE)/sqrt(N),
            
                ASV11=sd(ASV11,na.rm=TRUE)/sqrt(N),
 
                ASV12=sd(ASV12,na.rm=TRUE)/sqrt(N),
            
                ASV21=sd(ASV21,na.rm=TRUE)/sqrt(N),
                
                ASV24=sd(ASV24,na.rm=TRUE)/sqrt(N),
                
                ASV351=sd(ASV351,na.rm=TRUE)/sqrt(N))
```
now we plot. We will use different scales for different rows but I don't know how to do that here so we will generate multiple plots and combine them outside of R
```{r barplots}
library("tidyr"); packageVersion("tidyr")

summary_mean_long <-gather(simper_relevant_mean,taxon, mean, ASV1:ASV351 ,factor_key = TRUE)
summary_SE_long <-gather(simper_relevant_SE, taxon, SE, ASV1:ASV351 ,factor_key = TRUE)
summary_all_long<-summary_mean_long
summary_all_long$SE<-summary_SE_long$SE

pdf("Barplot.pdf")
ggplot(summary_all_long, aes( x=taxon, y=mean,fill=relclass,ymin=mean-SE, ymax=mean+SE))  +  
  geom_bar(stat="identity",col="black", position=position_dodge()) + 
  geom_errorbar(aes(group=interaction(relclass, taxon)), position=position_dodge(0.8),width=0.2) + 
  scale_fill_manual (values=c("darkorange3","darkgrey")) + 
  xlab("Genus") + 
  ylab ("Average Relative Abundance") 
dev.off()


```

generate a distance matrix and do an nmds
```{r nmds}
ord.nmds.unifrac <- ordinate(ps_relabund, method="NMDS", distance="unifrac")
ord.nmds.unifrac
```
now plot the ordination
```{r plot ordination}
#install.packages("paletteer")

nmds.unifrac.points <- as.data.frame(ord.nmds.unifrac$points)
nmds.unifrac.points$Core_Alpha <- ps_relabund@sam_data$Core_alpha
nmds.unifrac.points$RelDepth <- ps_relabund@sam_data$RelDepth
nmds.unifrac.points$Class <- ps_relabund@sam_data$Class
nmds.unifrac.points$RelClass <- ps_relabund@sam_data$RelClass

pdf("NMDS.pdf")
ggplot(nmds.unifrac.points, aes(x=MDS1, y=MDS2,  color=RelClass, fill=RelClass, shape=Core_Alpha)) +
  geom_point() + 
  scale_shape_manual(values = c(25,17,15,23,16,8))+
  xlab("NMDS Axis 1") + 
  ylab ("NMDS Axis 2") +
  scale_color_manual(values=c("darkorange3","darkgrey")) +
  scale_fill_manual(values=c("darkorange3","darkgrey"))
dev.off()

```
```{r envfit}
library(vegan)
nmds_envfit_reldepth <- envfit(ord.nmds.unifrac$points, env = as.data.frame(ps_relabund@sam_data$RelDepth), perm = 999) 
nmds_envfit_relclass <- envfit(ord.nmds.unifrac$points, env = as.data.frame(ps_relabund@sam_data$RelClass), perm = 999) 

```
now on to geochemistry

```{r reduced sulfur}
redsulf <- read.csv("../ReducedSulfur.csv")
pdf("ReducedSulfur.pdf")
ggplot(redsulf, aes( y=(start*-1), x=concentration,col=method, shape=method, ymin=-25, ymax=3))  +  
  geom_point(stat="identity") + 
  scale_color_manual (values=c("black","grey30", "grey60")) +
  scale_shape_manual (values =c (15, 15, 15)) + 
  geom_errorbarh( aes(xmin=concentration-stdev, xmax=concentration+stdev)) +
  xlab("Concentration") + 
  ylab ("Depth") +
  facet_wrap(~core)
dev.off()

```

```{r iron and sulfur}
library(reshape2)

geochem <- read.csv("../Geochemistry.csv", row.names=1)
geochem_long <-melt(geochem, id = c( "probe", "gels", "distance", "depth"))
iron <- geochem_long[c(97:160),]

pdf("Iron.pdf")
ggplot(data = subset(iron, !is.na(value)), aes(y=depth, x=value, color=variable, shape=variable, ymin=-25, ymax=3, xmin=0, xmax=200))  +  
  geom_path() +
  geom_point(stat="identity") + 
  scale_color_manual (values=c("chocolate1","chocolate4")) +
  facet_wrap(~probe)
dev.off()
```