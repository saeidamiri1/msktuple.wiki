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
