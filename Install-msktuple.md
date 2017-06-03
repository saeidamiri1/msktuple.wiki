We implemented and released a new library ` msktuple ` that provides an access to several alignment-free methods in one package that is continuously updated to support state-of-the-art alignment-free sequence modeling.  The ` msktuple` library is packed under R 3.4.0, so it will be compatible with R 3.4.0 (or later versions). The source code is  also provided on GitHub  https://github.com/saeidamiri1/msktuple/. To install on MAC and Win, download msktuple.tgz and msktuple.zip, respectively.  MAC OS installations can be installed directly from GitHub.


 ```{r, echo = TRUE}
install.packages("https://github.com/saeidamiri1/msktuple/blob/master/msktuple_1.0.tgz?raw=true", repos = NULL, type="source")

``` 


Also load the following libraries (dependencies), that are necessary to import sequences into R and to carry out some of the matrix, statistical, modeling and optimization calculations:
 ```{r, echo = TRUE}
library('msktuple')
library('seqinr')
library('MASS')
library('stats')
 ```