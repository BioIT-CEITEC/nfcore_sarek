# ###################################
# NEXTFLOW-GO SAREK RULES
#
rule nextflow_go_run:
  input: sheet = "samplesheet.csv",
         parameter = "params.yaml",
         sarek_conf = "sarek_conf.config",
         nfgo_conf = "nfgo_conf.config"
  output: report_html = "sarek_output/pipeline_info/pipeline_report.html",
          report_txt = "sarek_output/pipeline_info/pipeline_report.txt",
          software_version = "sarek_output/pipeline_info/software_versions.yml",
          multiqc_file =  "sarek_output/multiqc/multiqc_report.html"
  # nfgo_work_dir is the workDir the Snakefile spliced into nfgo_conf.config, whose directories it creates too.
  # The wrapper needs it because nextflow-go's -w beats -C: a path hard-coded there would put every task back in
  # one shared cache. It stays empty when that splice missed workDir (the Snakefile prints a WARNING for it), and
  # the wrapper then leaves -w out, so nfgo_conf.config's own value governs rather than a guess made here.
  params: sarek_version = config["sarek_version"],
          nfgo_bin = os.path.join(config["globalResources"], "tools", "nextflow-go", "v0.6", "bin", "nextflow-go"),
          nfgo_work_dir = NFGO_SCRATCH_DIRS.get("workDir", ""),
          profile = config["profile"]
  log:   "logs/all_samples/nextflow_go_run.log",
  threads: 1
  resources: mem = 2
  conda:   "../wrappers/nextflow_go_run/env.yaml"
  script:  "../wrappers/nextflow_go_run/script.py"