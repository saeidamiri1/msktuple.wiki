## Intall msktuple

We implemented and released a new library ` faktuple ` that provides access to several alignment-free method in one package that is continuously updated to support state-of-the-art alignment-free sequence modeling.  The ` faktuple` library is packed under R 3.3.3, so it will be compatible with R 3.3.3 (or later versions), it is available on CRANE. The source code is  also provided on GitHub  https://github.com/saeidamiri1/faktuple/. To install on MAC and Win, download faktuple.tgz and faktuple.zip, respectively.  MAC OS installations can be installed directly from GitHub.

 ```{r, echo = TRUE}
install.packages("https://github.com/saeidamiri1/faktuple/blob/master/
lktuple.tgz?raw=true", repos = NULL, type="source")

``` 


Also load the following libraries (dependencies), that are necessary to import sequences into R and to carry out some of the matrix, statistical, modeling and optimization calculations:
 ```{r, echo = TRUE}
library('faktuple')
library('seqinr')
library('MASS')
library('stats')
 ```