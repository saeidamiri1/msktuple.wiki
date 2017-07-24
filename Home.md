# msktuple: An Integrated R Library for Alignment-Free Multiple Sequence k-Tuple Analysis
> msktuple Version 1, last 07/24/2017.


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


where ![f3], ![f4], and ![f5]. We are looking for a dissimilarity ![f6] representing the difference between these two sequences. For n sequences, we can compute a paired dissimilarity(distance) matrix where each entry corresponds to the pairwise dissimilarity ![f6]. This dissimilarity matrix represents the dissimilarities between the n sequences. We relax the distance-metric requirement for the measure to satisfy the triangle inequality, and thus, it may be more appropriate to refer to these metrics as dissimilarity measures. 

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



Xu and Hao (2009) considered the the paired correlation to calculate dissimilarity which is referred to as CV-Tree, it is discussed in numerical part. Currently Amiri and Dinov (2016) study the Alighnment-Free in terms of the empirical distribution of location of element of k-tuple and it referred to as dissimilarity via location based k-tuple, see https://github.com/saeidamiri1/msktuple/blob/master/cmbp.pdf. These dissimilarities are implemented in the ```msktuple ``` library, the remaining explains this library. 
 
## Install msktuple

We implemented and released a new library ` msktuple ` that provides an access to several alignment-free methods in one package that is continuously updated to support state-of-the-art alignment-free sequence modeling.  The ` msktuple` library is packed under R 3.4.0, so it will be compatible with R 3.4.0 (or later versions). The source code is  also provided on GitHub  https://github.com/saeidamiri1/msktuple/. To install on MAC OS, run the following code,

 ```{r, echo = TRUE}
install.packages("https://github.com/saeidamiri1/msktuple/blob/master/msktuple_1.0.tgz?raw=true", repos = NULL, type="source")
``` 

To install on Win, download msktuple.zip [link](https://github.com/saeidamiri1/msktuple/blob/master/msktuple_1.0.zip?raw=true) and store it, then run the following command to install library

 ```{r, echo = TRUE}
install.packages("downloadfolder\msktuple_1.0.zip", repos=NULL, type="source")
``` 


Also load the following libraries (dependencies), that are necessary to import sequences into R and to carry out some of the matrix, parallel, and statistical calculations:
 ```{r, echo = TRUE}
library('msktuple')
library('seqinr')
library('ape')
library('MASS')
library('stats')
library('Biostrings')
library(foreach)
library(doParallel)
library(parallel)
 ```
Note: The ```Biostrings```  is a part of the bioconductor, it can be installed in R as below
```
source("https://bioconductor.org/biocLite.R")
biocLite('Biostrings')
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
XDATA<-CtoN(XDATA0)
```

The function  ```tuples(ell)``` generates all possible combinations for a given sliding window length.

 ```{r, echo = TRUE}
> tuples(ell=2)
[1] "11" "21" "31" "41" "12" "22" "32" "42" "13" "23" "33" "43" "14" "24" "34" "44"
```
To find all tuples of size ell inside the data set, 

 ```{r, echo = TRUE}
tuples(ell=2,sdata=XDATA) 
```

The frequency of sliding windows in the sequences can be calculated using ```freqcomb```
```
> st0<-tuples(ell=2)
> freqcomb(sdata=XDATA,stuples=st0)
```


Also the relative frequency of a specific combination of nucleotides can be obtained:

```{r, echo = TRUE}
> st0<-c("1212","12324","1122")
> freqcomb(sdata=XDATA,stuples=st0)
[[1]]
[1] 0.51020408 0.06122449 0.42857143

[[2]]
[1] 0.48554913 0.06936416 0.44508671

[[3]]
[1] 0.41395349 0.08837209 0.49767442

[[4]]
[1] 0.48235294 0.08235294 0.43529412

[[5]]
[1] 0.47619048 0.08571429 0.43809524

[[6]]
[1] 0.44324324 0.08648649 0.47027027

[[7]]
[1] 0.42352941 0.08823529 0.48823529

[[8]]
[1] 0.39664804 0.04189944 0.56145251

[[9]]
[1] 0.33774834 0.04966887 0.61258278
```


For a large dataset and big ```ell```, the calculation is time-consuming, hence it is necessary to  run functions parallely.  To expedite the calculations, use multiple cores; the ```detectCores()```  function in  ```library(parallel)``` detects the number of CPU cores on the current host, see below.  

 ```{r, echo = TRUE}
nc0<-detectCores() - 1
```
We added the ```Ncores``` argument to our functions for the number of cores. 
  
 ```{r, echo = TRUE}
tuples(ell=2,sdata=XDATA,Ncores=nc0) 
```




At the moment three methods, naive k-tuple, CV-Tree and lktuple are implemented. They can be invoked using the function 'dktuple' with option of ```nktuple```, ```cvtktuple```, and ```lktuple```, the default method is ```lktuple```. The following scripts illustrate how to utilize multiple cores to calculate the dissimilarity matrix using lktuple with ```ell=3```


 ```{r, echo = TRUE}
st0<-tuples(ell=3)
dis1<-dktuple(sdata=XDATA,stuples=st0,Ncores=nc0,method="lktuple")
 ```

Dendrogram plot can be generated with the following script, 

 ```{r, echo = TRUE}
hc1<-hclust(as.dist(t(dis1)), method = "average", members = NULL)
cluslab<-c('Ape','Baboon','Chimpanzee','Gibbon','Gorilla','Human', 'SuOrangutan',
           'Mouse','Rat')
plot(hc1,label=cluslab, xlab="",sub="")
 ```

The result is presented in the following figure
 <p><img src="https://raw.githubusercontent.com/saeidamiri1/msktuple/figure/figures/original.jpeg" alt="">


Also the dissimilarity matrix can be  calculated for a specific combination of nucleotides instead considering all possible combinations,  not necessarily the same lengths, the  function ```dktuple`` can be used for such situation, for instance, the following scripts consider the dissimilarity by using three specific combinations of nucleotides 

 ```{r, echo = TRUE}
st0<-c("1212","12324","1122")
dis1<-dktuple(sdata=XDATA,stuples=st0,Ncores=nc0,method="lktuple")
 ```

When ell is big, the procedure is time consuming because the function goes through all combinations, the solution is to find tuples of  length ell existing in the sequences data, see the following codes

 ```{r, echo = TRUE}
> st0<-tuples(ell=6,sdata=XDATA,Ncores=nc0)
> dis1<-dktuple(sdata=XDATA,stuples=st0,Ncores=nc0,method="lktuple")
0.753223 of tuples have very few frequencies 
so lktuple might not be reliable for your data. Plesase 
decrease the size of sliging window 
 or use CVTRee
 ```

It shows there are many tuples with few frequencies, since we use the distribution, the result is 
unreliable,  hence decreasing the ell would be necessary, 
 ```{r, echo = TRUE}
>st0<-tuples(ell=5,sdata=XDATA,Ncores=nc0)
>dis1<-dktuple(sdata=XDATA,stuples=st0,Ncores=nc0,method="lktuple")
 ```

To make sure the tuples exist in all sequences, run the following codes 
 ```{r, echo = TRUE}
l0<-length(XDATA)
s1<-tuples(ell=5,sdata=XDATA[[1]],Ncores=nc0)
s2<-tuples(ell=5,sdata=XDATA[[2]],Ncores=nc0)
st0<-intersect(s1,s2)
for(i in 3:l0){
  st0<-intersect(st0,tuples(ell=5,sdata=XDATA[[i]],Ncores=nc0))
}
```

The  function ```edktuple``` can be used to invoke the ensemble dissimilarity. Here combining the dissimilarity matrices obtained with the different windows lengths is referred to as ensembling.  Here is an example of computing the ensemble dissimilarity using `ell=2` and `3`

 ```{r, echo = TRUE}
rt0<-list()
rt0[[1]]<-tuples(ell=2)
rt0[[2]]<-tuples(ell=3)

dis<-edktuple(sdata=XDATA,rtuples=rt0,Ncores=nc0,method="lktuple")
hc<-hclust(as.dist(t(dis)), method = "average", members = NULL)
plot(hc,label=cluslab, xlab="",sub="")
 ```

The result is presented in the following figure
 <p><img src="https://raw.githubusercontent.com/saeidamiri1/msktuple/figure/figures/ens.jpeg" alt="">
 
 
### Reference: 
Amiri, S., & Dinov, I. D. (2017). msktuple: An R Library for Alignment-Free Multiple Sequence k-Tuple Analysis. 
Chemometrics and Intelligent Laboratory Systems. Accepted.

Amiri, S., \& Dinov, I. D. (2016). Comparison of genomic data via statistical distribution.
Journal of Theoretical Biology, 407, 318-327. 

Brown, W. M., Prager, E. M., Wang, A., & Wilson, A. C. (1982). Mitochondrial DNA sequences of primates: tempo and mode of evolution. Journal of molecular evolution, 18(4), 225-239.

Xu, Z., \& Hao, B. (2009). CV-Tree update: a newly designed phylogenetic study platform using composition vectors and whole genomes. Nucleic acids research, 37(suppl 2), W174-W178.