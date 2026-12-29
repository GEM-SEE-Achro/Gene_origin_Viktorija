knitr::opts_chunk$set(
  echo = FALSE,
  message = FALSE,
  warning = FALSE,
  fig.width = 12,
  fig.height = 6
)

library(tidyverse)
library(DT)
library(knitr)
library(plotly)
library(crosstalk)
library(gggenes)
library(kableExtra)
library(jsonlite)
library(ggrepel)
library(ggiraph)

load("report_data.RData")