# meta-lass

## From within R:
1. install.packages(c('devtools', 'shiny', 'DT', 'markdown'))
1. devtools::install_github('phraber/lassie')
1. shiny::runGitHub('meta-lass', 'phraber')

Tested with R 4.3.3 (shiny 1.8.0, DT 0.31) and R 4.6.2 (shiny 1.14.0, DT 0.34.0).

If you should encounter an error, please let me know!

If you are new to R, first download the latest version from https://cran.r-project.org

RStudio is a terrific front-end and integrated R environment, freely available at https://rstudio.com/products/rstudio/download/

If you have trouble making logo plots, please consider these dependencies:

WebLogo version 3 is written in python. It is necessary to have python 2.6, 2.7, 3.2, 3.3 or 3.4 and the extension package numpy installed before WebLogo will run. WebLogo also requires a recent version of ghostscript to create PNG and PDF output, and pdf2svg to generate SVG output.

For more information about making logo plots, including links to the required software packages, please see verify you have the items listed under "Dependencies" at http://weblogo.threeplusone.com/manual.html#download
