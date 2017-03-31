# #msktuple: A R library to run Multiple Sequence Free- Alignment via k-tuple

The traditional methods for comparing biological sequences are mostly based on an initial sequence alignment process, which fragments the data sequence to make it homologous to a reference (target) sequence using various string matching algorithms and specific cost functions. Some alignment-free sequence comparison methods have recently been introduced based on promoter frequency distance measures \cite{amiri2016comparison}. Most sequence aligners consider only local mutations of the genome, which may not be suitable for measuring events and mutations that involve longer segments of genomic arrangements.  Furthermore, the aligning algorithms are very time-consuming for large-scale data. For these reasons, alignment-free distance measures are potentially more attractive. Sequences are often represented by word-count vectors, and subsequent statistical inference relies on similarity scores defined for such feature vectors.  

Since these bases are not randomly distributed, it is natural to count the number of K-letter words (k-tuple) or any possible patterns that a pair of sequences have in common. Most alignment-free methods are based on word-counting, which considers the frequency of joint neighboring words without any correction of their locations in the sequence. Our approach is based on tracking the position of nucleotides in sequence and using the underlying distribution of data to recognize homologous genomic sequences.

The organization of this paper is as follows; Section 2 presents the alignment-free analysis technique using neighborhood base pair frequency and sequence distances, including Naive k-tuple, CV-Tree, and  locational k-tuple. Section 3 shows the toolkit implementation details including the \textit{faktuple} R library and the \textit{wkTuple} web service, as well as results of using nine different mammalian genomes obtained from NCBI database \cite{o2015reference}. Finally, section 4 presents conclusions and discussions of the broader impacts of this toolkit.






Dataset
\noindent

To validate the proposed methods and computational platform, we consider the Mitochondrial genome sequences of  different mammalian species are considered that were down- loaded from NCBI, see Table  \ref{Mitochondrial} for details. Such data might be appropriate to test and validate the proposed methods, because the Mitochondrial DNA is  highly conserved and has a rapid mutation rate, which makes it useful for examining transorganismic evolutionary relationships, see \cite{brown1982mitochondrial}. Sequence downloaded from NCBI are provided in the  standard \textit{fasta} format, e.g.,  {\sf mam9.fasta}  \footnote{\url{https://github.com/saeidamiri1/faktuple/tree/Mitochondrial}}.


| Species        | GenBank         | Length  |
| ------------- |:-------------:| -----:|
| Ape       | NC_002764.1         | 16586  |
|Baboon|Y18001.1|                 16521|
Chimpanzee|D38113.1|16554|
Gibbon|X99256 .1|                16472|
Gorilla|D38114.1|16364|
Human | V00662.1|                16569|
Mouse| J01420.1| 16295|Rat| AC\_000022.2|16300|
Sumatran Orangutan| NC\_002083.1 |   16499|


We implemented and released a new library {\sf faktuple} that provides access to several alignment-free method in one package that is continuously updated to support state-of-the-art alignment-free sequence modeling.  The {\sf faktuple} library is packed under R 3.3.2, so it will be compatible with R 3.3.2 (or later versions), the source code is provided on GitHub  \footnote{\url{https://github.com/saeidamiri1/faktuple/}}. To install on MAC and Win, download faktuple.tgz and faktuple.zip, respectively.  MAC OS installations can be installed directly from GitHub.

\begin{verbatim}
install.packages("https://github.com/saeidamiri1/faktuple/blob/master/
lktuple.tgz?raw=true", repos = NULL, type="source")
library('faktuple')
\end{verbatim} 

Also load the following libraries (dependencies), that are necessary to import sequences into R and to carry out some of the matrix, statistical, modeling and optimization calculations:
 ```{r, echo = TRUE}
library('seqinr')
library('MASS')
library('stats')
 ```
Read the data and save the data as a list, 

 ```{r, echo = TRUE}
XDATA0<-list()
XDATA0[[1]]<- read.fasta(file = 'https://raw.githubusercontent.com/saeidamiri1/faktuple/
Mitochondrial/Ape.fasta')
XDATA0[[2]]<- read.fasta(file = 'https://raw.githubusercontent.com/saeidamiri1/faktuple/
Mitochondrial/Baboon.fasta')
XDATA0[[3]]<- read.fasta(file = 'https://raw.githubusercontent.com/saeidamiri1/faktuple/
Mitochondrial/Commonchimpanzee.fasta')
XDATA0[[4]]<- read.fasta(file = 'https://raw.githubusercontent.com/saeidamiri1/faktuple/
Mitochondrial/Gibbon.fasta')
XDATA0[[5]]<- read.fasta(file = 'https://raw.githubusercontent.com/saeidamiri1/faktuple/
Mitochondrial/Gorilla.fasta')
XDATA0[[6]]<- read.fasta(file = 'https://raw.githubusercontent.com/saeidamiri1/faktuple/
Mitochondrial/Human.fasta')
XDATA0[[7]]<- read.fasta(file = 'https://raw.githubusercontent.com/saeidamiri1/faktuple/
Mitochondrial/Mouse.fasta')
XDATA0[[8]]<- read.fasta(file = 'https://raw.githubusercontent.com/saeidamiri1/faktuple/
Mitochondrial/Rat.fasta')
XDATA0[[9]]<- read.fasta(file = 'https://raw.githubusercontent.com/saeidamiri1/faktuple/
Mitochondrial/Sumatranorangutan.fasta')
 ```

