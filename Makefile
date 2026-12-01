.PHONY: all BE1 cord_blood sc_mixology report

all: BE1 cord_blood sc_mixology

# BE1 ------------------------------------------------------------------------

BE1: BE1_raw_log_rf BE1_raw_log_knn \
     BE1_libsize_rf BE1_libsize_knn \
     BE1_scran_rf BE1_scran_knn \
     BE1_scGPT_rf BE1_scGPT_knn \
     BE1_geneformer_rf BE1_geneformer_knn

BE1_raw_log_rf:
	Rscript pipeline.R /projects/shared/intronic_bam/datasets/BE1/BE1_sce.RDS raw_log rf

BE1_raw_log_knn:
	Rscript pipeline.R /projects/shared/intronic_bam/datasets/BE1/BE1_sce.RDS raw_log knn

BE1_libsize_rf:
	Rscript pipeline.R /projects/shared/intronic_bam/datasets/BE1/BE1_sce.RDS libsize rf

BE1_libsize_knn:
	Rscript pipeline.R /projects/shared/intronic_bam/datasets/BE1/BE1_sce.RDS libsize knn

BE1_scran_rf:
	Rscript pipeline.R /projects/shared/intronic_bam/datasets/BE1/BE1_sce.RDS scran rf

BE1_scran_knn:
	Rscript pipeline.R /projects/shared/intronic_bam/datasets/BE1/BE1_sce.RDS scran knn

BE1_scGPT_rf:
	Rscript pipeline.R /projects/shared/intronic_bam/datasets/BE1/BE1_sce.RDS scGPT rf

BE1_scGPT_knn:
	Rscript pipeline.R /projects/shared/intronic_bam/datasets/BE1/BE1_sce.RDS scGPT knn

BE1_geneformer_rf:
	Rscript pipeline.R /projects/shared/intronic_bam/datasets/BE1/BE1_sce.RDS geneformer rf

BE1_geneformer_knn:
	Rscript pipeline.R /projects/shared/intronic_bam/datasets/BE1/BE1_sce.RDS geneformer knn


# Cord blood -----------------------------------------------------------------

cord_blood: cord_blood_raw_log_rf cord_blood_raw_log_knn \
            cord_blood_libsize_rf cord_blood_libsize_knn \
            cord_blood_scran_rf cord_blood_scran_knn \
            cord_blood_scGPT_rf cord_blood_scGPT_knn \
            cord_blood_geneformer_rf cord_blood_geneformer_knn

cord_blood_raw_log_rf:
	Rscript pipeline.R /projects/shared/intronic_bam/datasets/cord_blood/cord_blood_sce.RDS raw_log rf

cord_blood_raw_log_knn:
	Rscript pipeline.R /projects/shared/intronic_bam/datasets/cord_blood/cord_blood_sce.RDS raw_log knn

cord_blood_libsize_rf:
	Rscript pipeline.R /projects/shared/intronic_bam/datasets/cord_blood/cord_blood_sce.RDS libsize rf

cord_blood_libsize_knn:
	Rscript pipeline.R /projects/shared/intronic_bam/datasets/cord_blood/cord_blood_sce.RDS libsize knn

cord_blood_scran_rf:
	Rscript pipeline.R /projects/shared/intronic_bam/datasets/cord_blood/cord_blood_sce.RDS scran rf

cord_blood_scran_knn:
	Rscript pipeline.R /projects/shared/intronic_bam/datasets/cord_blood/cord_blood_sce.RDS scran knn

cord_blood_scGPT_rf:
	Rscript pipeline.R /projects/shared/intronic_bam/datasets/cord_blood/cord_blood_sce.RDS scGPT rf

cord_blood_scGPT_knn:
	Rscript pipeline.R /projects/shared/intronic_bam/datasets/cord_blood/cord_blood_sce.RDS scGPT knn

cord_blood_geneformer_rf:
	Rscript pipeline.R /projects/shared/intronic_bam/datasets/cord_blood/cord_blood_sce.RDS geneformer rf

cord_blood_geneformer_knn:
	Rscript pipeline.R /projects/shared/intronic_bam/datasets/cord_blood/cord_blood_sce.RDS geneformer knn


# SC mixology ----------------------------------------------------------------

sc_mixology: sc_mixology_raw_log_rf sc_mixology_raw_log_knn \
             sc_mixology_libsize_rf sc_mixology_libsize_knn \
             sc_mixology_scran_rf sc_mixology_scran_knn \
             sc_mixology_scGPT_rf sc_mixology_scGPT_knn \
             sc_mixology_geneformer_rf sc_mixology_geneformer_knn

sc_mixology_raw_log_rf:
	Rscript pipeline.R /projects/shared/intronic_bam/datasets/sc_mixology/sc_mix.RDS raw_log rf

sc_mixology_raw_log_knn:
	Rscript pipeline.R /projects/shared/intronic_bam/datasets/sc_mixology/sc_mix.RDS raw_log knn

sc_mixology_libsize_rf:
	Rscript pipeline.R /projects/shared/intronic_bam/datasets/sc_mixology/sc_mix.RDS libsize rf

sc_mixology_libsize_knn:
	Rscript pipeline.R /projects/shared/intronic_bam/datasets/sc_mixology/sc_mix.RDS libsize knn

sc_mixology_scran_rf:
	Rscript pipeline.R /projects/shared/intronic_bam/datasets/sc_mixology/sc_mix.RDS scran rf

sc_mixology_scran_knn:
	Rscript pipeline.R /projects/shared/intronic_bam/datasets/sc_mixology/sc_mix.RDS scran knn

sc_mixology_scGPT_rf:
	Rscript pipeline.R /projects/shared/intronic_bam/datasets/sc_mixology/sc_mix.RDS scGPT rf

sc_mixology_scGPT_knn:
	Rscript pipeline.R /projects/shared/intronic_bam/datasets/sc_mixology/sc_mix.RDS scGPT knn

sc_mixology_geneformer_rf:
	Rscript pipeline.R /projects/shared/intronic_bam/datasets/sc_mixology/sc_mix.RDS geneformer rf

sc_mixology_geneformer_knn:
	Rscript pipeline.R /projects/shared/intronic_bam/datasets/sc_mixology/sc_mix.RDS geneformer knn


report:
	Rscript report.R