clean:
	rm -rf work/
	rm -rf results/*
	rm -rf .nextflow.log*

Sars-Cov-2:
	nextflow run main.nf -resume -profile test --platform ion --input data/metadata_sars-cov-2.csv
Influenza:
	nextflow run main.nf -resume -profile test --platform ion --input data/metadata_influenza.csv
amplicon:
	nextflow run main.nf -resume -profile test --platform ion --input data/metadata_amplicon.csv
