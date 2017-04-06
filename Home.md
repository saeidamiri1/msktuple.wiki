# msktuple: A R library to run Multiple Sequence Free- Alignment via k-tuple



The traditional methods for comparing biological sequences are mostly based on an initial sequence alignment process, which fragments the data sequence to make it homologous to a reference (target) sequence using various string matching algorithms and specific cost functions. Several alignment-free sequence comparison methods have recently been introduced based on promoter frequency distance measures. Most sequence aligners consider only local mutations of the genome, which may not be suitable for measuring events and mutations that involve longer segments of genomic arrangements.  Furthermore, the aligning algorithms are very time-consuming for large-scale data. For these reasons, alignment-free distance measures are potentially more attractive. Sequences are often represented by word-count vectors, and subsequent statistical inference relies on similarity scores defined for such feature vectors.  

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



where ![f3], ![f4], where ![f5]. We are looking for a distance metric ![f6] representing the difference between these two sequences. For n sequences, we can compute a paired distance matrix where each entry corresponds to the pairwise distance ![f6]. This dissimilarity matrix represents the distances between the n sequences. Note the distances that will discuss the following subsection might not fulfill the triangle inequalities so  it is more appropriate to refer to it as dissimilarity, although for the convenience we use distance. 

The direct application of ![f6] is in the phylogenetic tree that often is presented using clustering method, dendrogram; this clustering method represents an unsupervised technique for identifying natural classes within a set of data. The main idea is to group unlabeled data into subsets where the within-group sub-sequences are fairly homogeneous (in terms of their paired distance measures).  By using a dissimilarity matrix and a distance matrix, we designed a hierarchical algorithm that may be used to combine clusters and thereby obtain a phylogenetic tree. 

The output of this algorithm is a dendrogram, which provides a way to explore the resulting hierarchical classification. In order to achieve a hierarchical clustering, linkage-based algorithms (average linkage) are used

[f7]: http://chart.apis.google.com/chart?cht=tx&chl={p_{S_1i}}

[f8]: http://chart.apis.google.com/chart?cht=tx&chl={p_{S_2i}}

Let ![f7] and ![f8], i=1,...,4 be the relative frequency of A, T, C and G in the sequences ![S1] and ![S2], respectively. The distance between two sequences can be calculated via the Euclidean distance:

[f9]: http://chart.apis.google.com/chart?cht=tx&chl={D(S_1,S_2)=%20\sum_{i=1}^4%20(p_{S_1i}-p_{S_2i})^2.}

![f9]

[ell]: http://chart.apis.google.com/chart?cht=tx&chl={\ell}
[f10]: http://chart.apis.google.com/chart?cht=tx&chl={4^\ell}
[f11]:http://chart.apis.google.com/chart?cht=tx&chl={S_1[i,i%28x%29%2B\ell-1]}

Instead of using single nucleotides, one may consider a short word length ![ell] and map each sub-sequence of length ![L1], length of ![S1] into vectors of length ![ell] to assess the similarity of sequences, which is referred to as k-tuple. For the k-tuple with 2 sliding windows, there are 4^2 situations, i.e., {AA,AT,...,GG}; and for ![ell] sliding windows, there are ![f10] situations. Let's define a string of size ![ell] at the location i as ![f11]. Then all possible (or interesting) k-tuples are defined by:

[f12]:http://chart.apis.google.com/chart?cht=tx&chl={\mathcal{K}^\ell%20=%20\{\mathcal{K}_1,\ldots,\mathcal{K}_{\mathfrak{L}}%20\}}
 [f13]:http://chart.apis.google.com/chart?cht=tx&chl={\mathfrak{L}=4^\ell}
 [f14]:http://chart.apis.google.com/chart?cht=tx&chl={\nu_i=\{%20j:%20S_1[j\ldots%20j%28x%29%2B\ell-1]=\mathcal{K}_i\},~%20~~~i\in%20\{1,\ldots,\mathfrak{L}\}}
 
 [f15]:http://chart.apis.google.com/chart?cht=tx&chl={\upsilon_i=%20\mid%20\nu_i%20\mid}
 
 ![f12],
where ![f13], define the count of them by
![f14]
![f15]

[f16]:http://chart.apis.google.com/chart?cht=tx&chl={\nu_i}
[f17]:http://chart.apis.google.com/chart?cht=tx&chl={p_{S_1i}=\frac{\upsilon_i}{L_1-\ell},~~~~~~~%20i\in%20\{1,\ldots,\mathfrak{L}\}}

where |.| is the cardinality of a set, in this case the number of elements of ![f16]. Thus, the relative frequency can be expressed as:

![f17]

where ![L1] is the length of sequence. Using these relative frequencies as proxies of the corresponding probabilities, the between-sequence distance can be obtained as follows: 

[f18]:http://chart.apis.google.com/chart?cht=tx&chl={D(S_1,S_2)=\sum_{i=1}^{\mathfrak{L}}%20\big(p_{S_1i}-p_{S_2i}\big%20)^2}

![f18]

This is referred to as the naive k-tuple.  We use  the (normalized) average frequency distance measure

[f19]:http://chart.apis.google.com/chart?cht=tx&chl={D(S_1,S_2)=%20\frac{1}{\mathfrak{L}}\sum_{i=1}^{\mathfrak{L}}%20\big(p_{S_1i}-p_{S_2i}\big%20)^2.}
 ![f19]

## Install msktuple

We implemented and released a new library `msktuple` that provides access to several alignment-free methods in one package that is continuously updated to support state-of-the-art alignment-free sequence modeling.  The ` msktuple` library is packed under R 3.3.3, so it will be compatible with R 3.3.3 (or later versions), it is available on CRANE. 
 ```{r, echo = TRUE}
install.packages("msktuple")
``` 

The source code is  also provided on GitHub  https://github.com/saeidamiri1/msktuple/. To install on MAC and Win, download faktuple.tgz and faktuple.zip, respectively.  MAC OS installations can be installed directly from GitHub.

 ```{r, echo = TRUE}
install.packages("https://github.com/saeidamiri1/faktuple/blob/master/
msktuple.tgz?raw=true", repos = NULL, type="source")
``` 

Also load the following libraries (dependencies), that are necessary to import sequences into R and to carry out some of the matrix, statistical, modeling and optimization calculations:
 ```{r, echo = TRUE}
library('faktuple')
library('seqinr')
library('MASS')
library('stats')
 ```
 




## Dataset-mitochondrial

To explain the proposed methods and computational platform, we consider the Mitochondrial genome sequences of  different mammalian species are considered that were downloaded from NCBI, see  the table  in the below for details. Such data might be appropriate to test and validate the proposed methods, because the Mitochondrial DNA is  highly conserved and has a rapid mutation rate, which makes it useful for examining transorganismic evolutionary relationships, see Brown et al.
 (1982). Sequence downloaded from NCBI are provided in the  standard `fasta` format, e.g.,  ` mam9.fasta`  https://github.com/saeidamiri1/faktuple/tree/Mitochondrial.


| Species        | GenBank         | Length  |
| ------------- |:-------------:| -----:|
| Ape       | NC_002764.1         | 16586  |
|Baboon|Y18001.1|                 16521|
|Chimpanzee|D38113.1|16554|
|Gibbon|X99256 .1|                16472|
|Gorilla|D38114.1|16364|
|Human | V00662.1|                16569|
|Mouse| J01420.1| 16295|
|Rat| AC\_000022.2|16300|
|Sumatran Orangutan| NC\_002083.1 |   16499|


Read the data and save the data as a list, 

 ```{r, echo = TRUE}
XDATA0<-list()
XDATA0[[1]]<- read.fasta(file = 'https://raw.githubusercontent.com/saeidamiri1/msktuple/
Mitochondrial/Ape.fasta')
XDATA0[[2]]<- read.fasta(file = 'https://raw.githubusercontent.com/saeidamiri1/msktuple/
Mitochondrial/Baboon.fasta')
XDATA0[[3]]<- read.fasta(file = 'https://raw.githubusercontent.com/saeidamiri1/msktuple/
Mitochondrial/Commonchimpanzee.fasta')
XDATA0[[4]]<- read.fasta(file = 'https://raw.githubusercontent.com/saeidamiri1/msktuple/
Mitochondrial/Gibbon.fasta')
XDATA0[[5]]<- read.fasta(file = 'https://raw.githubusercontent.com/saeidamiri1/msktuple/
Mitochondrial/Gorilla.fasta')
XDATA0[[6]]<- read.fasta(file = 'https://raw.githubusercontent.com/saeidamiri1/msktuple/
Mitochondrial/Human.fasta')
XDATA0[[7]]<- read.fasta(file = 'https://raw.githubusercontent.com/saeidamiri1/msktuple/
Mitochondrial/Mouse.fasta')
XDATA0[[8]]<- read.fasta(file = 'https://raw.githubusercontent.com/saeidamiri1/msktuple/
Mitochondrial/Rat.fasta')
XDATA0[[9]]<- read.fasta(file = 'https://raw.githubusercontent.com/saeidamiri1/msktuple/
Mitochondrial/Sumatranorangutan.fasta')
 ```

If multiple sequences are combined in an single fasta file,  the code still works. In practice, we combine all sequences into a single object that can be saved as file,  e.g.,  'mamma9.fasta', and stored in GitHub. Data files can be imported using the following code:

 ```{r, echo = TRUE}
XDATA0<-read.fasta(file = 'https://raw.githubusercontent.com/saeidamiri1/msktuple/Mitochondrial/mamm9.fasta')
 ```

R works faster with numeric value and requires less resources, hence it is appropriate to convert the data from {A,T,C,G} to {1,2,3,4}, the following code carries out this conversion 
 ```{r, echo = TRUE}
XDATA<-AllCtoN(XDATA0)
```
At the moment three methods, naive k-tuple, CV-Tree and lktuple are implemented. They can be invoked using the  function 'dktuple' with option of ```rktuple```, ```rhoktuple``` and ```lktuple```, the default method is ```lktuple```. The following code calculates the ```dissimilarity``` using lktuple with ```\ell=3```

 ```{r, echo = TRUE}
dis<-dktuple(XDATA,ell=3, method='lktuple')
```

Dendrogram plots can be generated with the following script, 

 ```{r, echo = TRUE}
hc<-hclust(as.dist(t(dis)), method = "average", members = NULL)
cluslab<-c('Ape','Baboon','Chimpanzee','Gibbon','Gorilla','Human',
'Mouse','Rat','SuOrangutan')
plot(hc,label=cluslab)
 ```

 The result is presented in the following figure
 <p><img src="https://raw.githubusercontent.com/saeidamiri1/msktuple/figure/figures/fig1.jpeg" alt="">

To speed-up the process, one can access more cores to run the calculations. This script illustrates how to utilize multiple cores: 

 ```{r, echo = TRUE}
library(foreach)
library(doParallel)
library(parallel)
no_cores <- detectCores() - 1
dis1<-dktuple(XDATA,ell=3,no_cores)
hc1<-hclust(as.dist(t(dis1)), method = "average", members = NULL)
plot(hc1,label=cluslab)
 ```

The  function ```Edktuple``` can be used to invoke the ```ensemble``` dissimilarity. Here is an example of computing the ensemble dissimilarity using `ell=2` and `3`

 ```{r, echo = TRUE}
dis<-Edktuple(XDAT,Rell=c(2,3),Ncores=no_cores,method="lktuple")
hc<-hclust(as.dist(t(dis)), method = "average", members = NULL)
plot(hc,label=cluslab)
 ```

The result is presented in the following figure
 <p><img src="https://raw.githubusercontent.com/saeidamiri1/msktuple/figure/figures/fig2.jpeg" alt="">
 
 
 
### Reference: 
Brown, W. M., Prager, E. M., Wang, A., & Wilson, A. C. (1982). Mitochondrial DNA sequences of primates: tempo and mode of evolution. Journal of molecular evolution, 18(4), 225-239.

 Amiri, S., \& Dinov, I. D. (2016). Comparison of genomic data via statistical distribution.
Journal of Theoretical Biology, 407, 318-327 
Amiri, S., Clarke, B., \& Clarke, J. (2017). Clustering categorical data via ensembling dissimilarity matrices. To appear in Journal of Computational and Graphics Statistics. 

