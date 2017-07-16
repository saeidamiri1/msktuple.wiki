# msktuple: An R Library for Alignment-Free Multiple Sequence k-Tuple Analysis
> msktuple Version 1, last 07/10/2017.


The traditional methods for comparing biological sequences are mostly based on an initial sequence alignment process, which fragments the data sequence to make it homologous to a reference (target) sequence using various string matching algorithms and specific cost functions. Several alignment-free sequence comparison methods have recently been introduced based on promoter frequency distance measures. Most sequence aligners consider only local mutations of the genome, which may not be suitable for measuring events and mutations that involve longer segments of genomic arrangements.  Furthermore, the aligning algorithms are very time-consuming for large-scale data. For these reasons, alignment-free dissimilarity measures are potentially more attractive. Sequences are often represented by word-count vectors, and subsequent statistical inference relies on similarity scores defined for such feature vectors.  

Since these bases are not randomly distributed, it is natural to count the number of K-letter words (k-tuple) or any possible patterns that a pair of sequences have in common. Most alignment-free methods are based on word-counting, which considers the frequency of joint neighboring words without any correction of their locations in the sequence. Our approach is based on tracking the position of nucleotides in sequence and using the underlying distribution of data to recognize homologous genomic sequences.

[S1]:http://chart.apis.google.com/chart?cht=tx&chl={S_1}
[S2]:http://chart.apis.google.com/chart?cht=tx&chl={S_2}
[L1]:http://chart.apis.google.com/chart?cht=tx&chl={L_1}
[L2]:http://chart.apis.google.com/chart?cht=tx&chl={L_2}

## Alignment-Free Sequence Analysis via K-tuple
 Consider two sequences, ![S1] and ![S2], with different lengths, ![L1] and ![L2], that can be represented
 
 [f1]: http://chart.apis.google.com/chart?cht=tx&chl={S_1=s_{11}\ldots%20s_{1L_1}}
 [f2]: http://chart.apis.google.com/chart?cht=tx&chl={S_2=%20s_{21}%20\ldots%20s_{2L_2}}

![f1]

![f2]

[f3]:http://chart.apis.google.com/chart?cht=tx&chl={{s_{1i},s_{2j}}\in%20\{ATCG\}}

[f4]: http://chart.apis.google.com/chart?cht=tx&chl={i=1,\ldots,L_1,j=1,\ldots,L_2} 
[f5]:http://chart.apis.google.com/chart?cht=tx&chl={L_1%20\neq%20L_2%20}
[f6]:http://chart.apis.google.com/chart?cht=tx&chl={D(.,.)}


where ![f3], ![f4], and ![f5]. We are looking for a dissimilarity ![f6] representing the difference between these two sequences. For n sequences, we can compute a paired dissimilarity(distance) matrix where each entry corresponds to the pairwise dissimilarity ![f6]. This dissimilarity matrix represents the dissimilarities between the n sequences. We relax the distance-metric requirement for the measure to satisfy the triangle inequality, and thus, it may be more appropriate to refer to these metrics as dissimilarity measures, although it’s shorter and more convenient to call them distances. 

The direct application of ![f6] is in the phylogenetic tree that often is presented using clustering method, dendrogram; this clustering method represents an unsupervised technique for identifying natural classes within a set of data. The main idea is to group unlabeled data into subsets where the within-group sub-sequences are fairly homogeneous (in terms of their paired dissimilarity measures).  By using a dissimilarity matrix and a dissimilarity(distance) matrix, we designed a hierarchical algorithm that may be used to combine clusters and thereby obtain a phylogenetic tree. 

The output of this algorithm is a dendrogram, which provides a way to explore the resulting hierarchical classification. In order to achieve a hierarchical clustering, linkage-based algorithms (average linkage) are used

[f7]: http://chart.apis.google.com/chart?cht=tx&chl={p_{S_1i}}

[f8]: http://chart.apis.google.com/chart?cht=tx&chl={p_{S_2i}}

Let ![f7] and ![f8], i=1,...,4 be the relative frequency of A, T, C and G in the sequences ![S1] and ![S2], respectively. The dissimilarity between two sequences can be calculated via the Euclidean distance:

[f9]: http://chart.apis.google.com/chart?cht=tx&chl={D(S_1,S_2)=%20\sum_{i=1}^4%20(p_{S_1i}-p_{S_2i})^2.}

![f9]

[ell]: http://chart.apis.google.com/chart?cht=tx&chl={\ell}
[f10]: http://chart.apis.google.com/chart?cht=tx&chl={4^\ell}
[f11]:http://chart.apis.google.com/chart?cht=tx&chl={S_1[i,i%28x%29%2B\ell-1]}

Instead of using single nucleotides, one may consider a short word length ![ell] and map each sub-sequence of length ![L1], length of ![S1] into vectors of length ![ell] to assess the similarity of sequences, which is referred to as k-tuple. For the k-tuple with 2 sliding windows, there are 4^2 possible combinations, i.e., {AA,AT,...,GG}; and for ![ell] sliding windows, there are ![f10] combinations. Let's define a string of size ![ell] at the location i as ![f11]. Then all possible (or interesting) k-tuples are defined by:

[f12]:http://chart.apis.google.com/chart?cht=tx&chl={\mathcal{K}^\ell%20=%20\{\mathcal{K}_1,\ldots,\mathcal{K}_{\mathfrak{L}}%20\}}
 [f13]:http://chart.apis.google.com/chart?cht=tx&chl={\mathfrak{L}=4^\ell}
 [f14]:http://chart.apis.google.com/chart?cht=tx&chl={\nu_i=\{%20j:%20S_1[j\ldots%20j%28x%29%2B\ell-1]=\mathcal{K}_i\},~%20~~~i\in%20\{1,\ldots,\mathfrak{L}\}}
 
 [f15]:http://chart.apis.google.com/chart?cht=tx&chl={\upsilon_i=%20\mid%20\nu_i%20\mid}
 
 ![f12],

where ![f13], define the count of them by

![f14]
![f15]

[f16]:http://chart.apis.google.com/chart?cht=tx&chl={\nu_i}
[f17]:http://chart.apis.google.com/chart?cht=tx&chl={p_{S_1i}=\frac{\upsilon_i}{L_1-\ell},~~~~~~~%20i\in%20\{1,\ldots,\mathfrak{L}\}},

where |.| is the cardinality of a set, in this case the number of elements of ![f16]. Thus, the relative frequency can be expressed as:

![f17]

where ![L1] is the length of sequence. Using these relative frequencies as proxies of the corresponding probabilities, the between-sequence dissimilarity can be obtained as follows: 

[f18]:http://chart.apis.google.com/chart?cht=tx&chl={D(S_1,S_2)=\sum_{i=1}^{\mathfrak{L}}%20\big(p_{S_1i}-p_{S_2i}\big%20)^2}

![f18]

This is referred to as the naive k-tuple.  We use  the (normalized) average frequency dissimilarity measure

[f19]:http://chart.apis.google.com/chart?cht=tx&chl={D(S_1,S_2)=%20\frac{1}{\mathfrak{L}}\sum_{i=1}^{\mathfrak{L}}%20\big(p_{S_1i}-p_{S_2i}\big%20)^2.}
 ![f19]



Xu and Hao (2009) considered the the paired correlation to calculate dissimilarity which is referred to as CV-Tree, it is discussed in numerical part.  The other dissimilarity  that is considered here is in terms of the empirical distribution of location of element of k-tuple and it referred to as dissimilarity via location based k-tuple. 
 
## Install msktuple

We implemented and released a new library ` msktuple ` that provides an access to several alignment-free methods in one package that is continuously updated to support state-of-the-art alignment-free sequence modeling.  The ` msktuple` library is packed under R 3.4.0, so it will be compatible with R 3.4.0 (or later versions). The source code is  also provided on GitHub  https://github.com/saeidamiri1/msktuple/. To install on MAC OS, run the following code,

 ```{r, echo = TRUE}
install.packages("https://github.com/saeidamiri1/msktuple/blob/master/msktuple_1.0.tgz?raw=true", repos = NULL, type="source")
``` 

To install on Win, download msktuple.zip [link](https://github.com/saeidamiri1/msktuple/blob/master/msktuple_1.0.zip?raw=true) and store it, then run the following command to install library

 ```{r, echo = TRUE}
install.packages("downloadfolder\msktuple_1.0.zip", repos=NULL, type="source")
``` 


Also load the following libraries (dependencies), that are necessary to import sequences into R and to carry out some of the matrix, statistical, modeling and optimization calculations:
 ```{r, echo = TRUE}
library('msktuple')
library('seqinr')
library('ape')
library('MASS')
library('stats')
 ```

## Dataset-mitochondrial

To explain the proposed methods and computational platform, we consider the Mitochondrial genome sequences of  different mammalian species are considered that were downloaded from NCBI, see  the table  in the below for details. Such data might be appropriate to discuss the proposed methods, because the Mitochondrial DNA is  highly conserved and has a rapid mutation rate, which makes it useful for examining transorganismic evolutionary relationships, see Brown et al.
 (1982). Sequence downloaded from NCBI are provided in the  standard `fasta` format, see

  https://github.com/saeidamiri1/msktuple/tree/Mitochondrial.


| Species        | GenBank         | Length  |
| ------------- |:-------------:| -----:|
| Ape       | NC_002764.1         | 16586  |
|Baboon|Y18001.1|                 16521|
|Chimpanzee|D38113.1|16554|
|Gibbon|X99256 .1|                16472|
|Gorilla|D38114.1|16364|
|Human | V00662.1|                16569|
|Sumatran Orangutan| NC\_002083.1 |   16499|
|Mouse| J01420.1| 16295|
|Rat| AC\_000022.2|16300|


R can directly read the sequences from NCBI,

 
 ```{r, echo = TRUE}
XDATA0<-list()
XDATA0[[1]]<-  read.GenBank("NC_002764.1",as.character = TRUE)[1]
XDATA0[[2]] <- read.GenBank("Y18001.1",as.character = TRUE)[1]
XDATA0[[3]] <- read.GenBank("D38113.1",as.character = TRUE)[1]
XDATA0[[4]] <- read.GenBank("X99256.1",as.character = TRUE)[1]
XDATA0[[5]] <- read.GenBank("D38114.1",as.character = TRUE)[1]
XDATA0[[6]] <- read.GenBank("V00662.1",as.character = TRUE)[1]
XDATA0[[7]] <- read.GenBank("NC_002083.1",as.character = TRUE)[1]
XDATA0[[8]] <- read.GenBank("J01420.1",as.character = TRUE)[1]
XDATA0[[9]] <- read.GenBank("AC_000022.2",as.character = TRUE)[1]
 ```

Or the sequences can be imported to R using  ```read.fasta()```
 
 ```{r, echo = TRUE}# XDATA0<-list()
 XDATA0[[1]]<- read.fasta(file = 'https://raw.githubusercontent.com/saeidamiri1/msktuple/Mitochondrial/Ape.fasta')
 XDATA0[[2]]<- read.fasta(file = 'https://raw.githubusercontent.com/saeidamiri1/msktuple/Mitochondrial/Baboon.fasta')
 XDATA0[[3]]<- read.fasta(file = 'https://raw.githubusercontent.com/saeidamiri1/msktuple/Mitochondrial/Commonchimpanzee.fasta')
 XDATA0[[4]]<- read.fasta(file = 'https://raw.githubusercontent.com/saeidamiri1/msktuple/Mitochondrial/Gibbon.fasta')
 XDATA0[[5]]<- read.fasta(file = 'https://raw.githubusercontent.com/saeidamiri1/msktuple/Mitochondrial/Gorilla.fasta')
 XDATA0[[6]]<- read.fasta(file = 'https://raw.githubusercontent.com/saeidamiri1/msktuple/Mitochondrial/Human.fasta')
 XDATA0[[7]]<- read.fasta(file = 'https://raw.githubusercontent.com/saeidamiri1/msktuple/Mitochondrial/Mouse.fasta')
 XDATA0[[8]]<- read.fasta(file = 'https://raw.githubusercontent.com/saeidamiri1/msktuple/Mitochondrial/Rat.fasta') 
XDATA0[[9]]<-
 read.fasta(file= 'https://raw.githubusercontent.com/saeidamiri1/msktuple/Mitochondrial/Sumatranorangutan.fasta') 
```

If multiple sequences are combined in a single fasta file,  the code still works. We combined all sequences into a single object 'mammal9.fasta', and stored in GitHub. Data files can be imported using the following code:

 ```{r, echo = TRUE}
XDATA0<-read.fasta(file = 'https://raw.githubusercontent.com/saeidamiri1/msktuple/Mitochondrial/mammal9.fasta')
 ```

R works faster with numeric values and requires less resources, hence it is appropriate to convert the data from {A,T,C,G} to {1,2,3,4}, the following code carries out this conversion 
 ```{r, echo = TRUE}
XDATA<-AllCtoN(XDATA0)
```




The function  ```allcomb(ell)``` generates all possible combinations for a given sliding window length.

 ```{r, echo = TRUE}
> allcomb(2)
 [1] "aa" "ta" "ca" "ga" "at" "tt" "ct" "gt" "ac" "tc" "cc" "gc" "ag" "tg" "cg" "gg"
```

The frequency of sliding windows in the sequences can be calculated using ```freqcomb```
```
> freqcomb(XDATA,ell=2)
[[1]]
 [1] 0.08374194 0.09135484 0.10116129 0.03883871 0.08412903 0.05251613 0.09212903 0.02548387
 [9] 0.10012903 0.07516129 0.07967742 0.04354839 0.04709677 0.03516129 0.02554839 0.02432258

[[2]]
 [1] 0.08316575 0.09088550 0.09957833 0.03866364 0.08102498 0.05325981 0.09127473 0.02718132
 [9] 0.10055141 0.07408368 0.08154395 0.04391826 0.04755109 0.03451184 0.02763542 0.02517029

[[3]]
 [1] 0.07962423 0.09264658 0.09556203 0.04036281 0.08286362 0.05364431 0.09316489 0.02669258
 [9] 0.09530288 0.07670878 0.08448332 0.04425008 0.05034014 0.03336573 0.02753482 0.02345319

[[4]]
 [1] 0.07845052 0.08476562 0.09934896 0.03984375 0.07825521 0.04850260 0.09173177 0.02662760
 [9] 0.09707031 0.07727865 0.08763021 0.04876302 0.04863281 0.03457031 0.03196615 0.02656250

[[5]]
 [1] 0.07889042 0.09030100 0.09705554 0.04019936 0.08269395 0.05174110 0.09246508 0.02885435
 [9] 0.09417011 0.07816906 0.08348088 0.04452751 0.05062627 0.03554331 0.02734606 0.02393600

[[6]]
 [1] 0.07834758 0.08890184 0.09893810 0.03995079 0.07970733 0.05192955 0.09324009 0.02700078
 [9] 0.09660710 0.07782958 0.08495208 0.04590780 0.05147630 0.03321678 0.02816628 0.02382802

[[7]]
 [1] 0.07876221 0.08195440 0.10390879 0.03921824 0.07635179 0.04631922 0.09381107 0.02469055
 [9] 0.09889251 0.08026059 0.09087948 0.04814332 0.04983713 0.03263844 0.02957655 0.02475570

[[8]]
 [1] 0.09499148 0.11046283 0.08955028 0.04333290 0.10810279 0.07158778 0.07991347 0.02845155
 [9] 0.08306018 0.07119444 0.05716533 0.03395831 0.05211748 0.03481054 0.01874918 0.02255146

[[9]]
 [1] 0.09464966 0.10148547 0.09346654 0.04456422 0.10187985 0.06474300 0.08189825 0.02688313
 [9] 0.08544761 0.07545682 0.06526883 0.03516498 0.05212304 0.03371894 0.02070461 0.02254502
```


Also the relative frequency of a specific combination of nucleotides can be obtained:

```{r, echo = TRUE}
> ell0<-c("ca" ,"ccc", "tact", "cctag")
> freqcomb(XDATA,ell=ell0)
[[1]]
[1] 0.74453941 0.17331434 0.06125356 0.02089269

[[2]]
[1] 0.73444976 0.18468900 0.06459330 0.01626794

[[3]]
[1] 0.71359458 0.19738752 0.06289308 0.02612482

[[4]]
[1] 0.72288015 0.20085268 0.05542397 0.02084320

[[5]]
[1] 0.72407045 0.19178082 0.06066536 0.02348337

[[6]]
[1] 0.72041490 0.19330504 0.06129184 0.02498821

[[7]]
[1] 0.71782178 0.20567057 0.05310531 0.02340234

[[8]]
[1] 0.79050926 0.12557870 0.06539352 0.01851852

[[9]]
[1] 0.76616379 0.15193966 0.05872845 0.02316810
```

At the moment three methods, naive k-tuple, CV-Tree and lktuple are implemented. They can be invoked using the  function 'dktuple' with option of ```nktuple```, ```cvtktuple```, and ```lktuple```, the default method is ```lktuple```. The following code calculates the dissimilarity matrix using lktuple with ```ell=3```

```{r, echo = TRUE}
dis<-dktuple(XDATA,ell=3, method='lktuple')
```

Dendrogram plots can be generated with the following script, 

 ```{r, echo = TRUE}
hc<-hclust(as.dist(t(dis)), method = "average", members = NULL)
cluslab<-c('Ape','Baboon','Chimpanzee','Gibbon','Gorilla','Human', 'SuOrangutan',
           'Mouse','Rat')
plot(hc,label=cluslab, xlab="",sub="")
 ```

 The result is presented in the following figure
 <p><img src="https://raw.githubusercontent.com/saeidamiri1/msktuple/figure/figures/original.jpeg" alt="">

To speed-up the process, use more than one core. This script illustrates how to utilize multiple cores: 

 ```{r, echo = TRUE}
library(foreach)
library(doParallel)
library(parallel)
no_cores<-detectCores() - 1
dis1<-dktuple(XDATA,ell=3,Ncores=no_cores, method='lktuple')
hc1<-hclust(as.dist(t(dis1)), method = "average", members = NULL)
plot(hc1,label=cluslab, xlab="",sub="")
 ```

Also the dissimilarity matrix can be  calculated for a specific combination of nucleotides instead considering all possible combinations,  the discussed function can be used for such situation, for instance, the following codes consider the dissimilarity by using three specific combinations of nucleotides 

 ```{r, echo = TRUE}
ell0<-c("atat","atctg","aatt")
dis1<-dktuple(XDATA,ell=ell0,Ncores=no_cores,method="lktuple")
 ```



The  function ```Edktuple``` can be used to invoke the ensemble dissimilarity. Here combining the dissimilarity matrices obtained with the different windows lengths is referred to as ensembling.  Here is an example of computing the ensemble dissimilarity using `ell=2` and `3`

 ```{r, echo = TRUE}
dis<-edktuple(XDATA,Rell=c(2,3),Ncores=no_cores,method="lktuple")
hc<-hclust(as.dist(t(dis)), method = "average", members = NULL)
plot(hc,label=cluslab, xlab="",sub="")
 ```

The result is presented in the following figure
 <p><img src="https://raw.githubusercontent.com/saeidamiri1/msktuple/figure/figures/ens.jpeg" alt="">
 
 
### Reference: 

Brown, W. M., Prager, E. M., Wang, A., & Wilson, A. C. (1982). Mitochondrial DNA sequences of primates: tempo and mode of evolution. Journal of molecular evolution, 18(4), 225-239.

Amiri, S., \& Dinov, I. D. (2016). Comparison of genomic data via statistical distribution.
Journal of Theoretical Biology, 407, 318-327 

Amiri, S., Clarke, B, \& Clarke, J. (2017). Clustering categorical data via ensembling dissimilarity matrices. 
Journal of Computational and Graphical Statistics. Doi: 10.1080/10618600.2017.1305278

Xu, Z., \& Hao, B. (2009). CV-Tree update: a newly designed phylogenetic study platform using composition vectors and whole genomes. Nucleic acids research, 37(suppl 2), W174-W178.