library(yaml)

site_src <- snakemake@params[["site_src"]]   # scripts/report_site
work_dir <- snakemake@params[["work_dir"]]   # results/{sample}/report_src

# render_site() needs the pages and the data in one directory, so a working copy is made
# for this sample. It is removed again once the pages are rendered.
unlink(work_dir, recursive = TRUE)
dir.create(work_dir, recursive = TRUE)
file.copy(list.files(site_src, full.names = TRUE), work_dir)
file.copy(snakemake@input[["data"]], file.path(work_dir, "report_data.RData"))

site <- read_yaml(file.path(work_dir, "_site.yml"))
site$navbar$title <- paste("Gene Origin Report:", snakemake@params[["sample"]])
write_yaml(site, file.path(work_dir, "_site.yml"))

rmarkdown::render_site(work_dir, quiet = TRUE)

# The working copy is not a result.
unlink(work_dir, recursive = TRUE)
