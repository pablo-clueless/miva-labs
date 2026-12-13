# Renders the report and copies both submission files to output/
# Run from the project folder: Rscript build.R

dir.create("output", showWarnings = FALSE)
pdf <- rmarkdown::render("report.Rmd", envir = new.env())
file.copy(pdf, "output/DTS204_Lab_Samson_Okunola.pdf", overwrite = TRUE)
file.copy("analysis.R", "output/DTS204_Lab_Samson_Okunola.R", overwrite = TRUE)
