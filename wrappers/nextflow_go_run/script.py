######################################
# wrapper for rule: nextflow_go_run
######################################
import os
import subprocess
from snakemake.shell import shell

shell.executable("/bin/bash")

pwd = os.getcwd()
log_filename = os.path.join(pwd,str(snakemake.log))

f = open(log_filename, 'wt')
f.write("\n##\n## RULE: nextflow_go_run \n##\n")
f.close()

version = str(subprocess.Popen("conda list ", shell=True, stdout=subprocess.PIPE).communicate()[0], 'utf-8')
f = open(log_filename, 'at')
f.write("## CONDA: "+version+"\n")
f.close()

def nfgo_work_dir_flag(value):
    """` -w <dir>` for the task's own nextflow workDir, which the Snakefile spliced into nfgo_conf.config.

    -w is only here because it beats the -C config: a path hard-coded in this wrapper would win over the config
    and put every task back into one shared workDir, where -resume can pick up another task's cache. Empty value
    means the config was not spliced in (the Snakefile prints a WARNING for that), so no flag is passed and the
    config's own workDir governs.
    """
    work_dir = str(value).strip()
    return " -w " + work_dir if work_dir else ""


command = snakemake.params.nfgo_bin + " run nf-core/sarek -r " + snakemake.params.sarek_version + " \
	-v 'pvc-scratch:/mnt/data/scratch' \
	-v 'pvs-resources:/mnt/data/resources' \
	-head-env 'HTTPS_PROXY=http://proxy.ics.muni.cz:3128,https_proxy=http://proxy.ics.muni.cz:3128,NO_PROXY=10.43.0.1' \
	-head-memory 4096Mi -head-cpus 1 \
	-head-image  cerit.io/nextflow/nextflow:25.10.2 \
	" + nfgo_work_dir_flag(snakemake.params.nfgo_work_dir) + "\
	-c " + snakemake.input.sarek_conf + " \
	-C " + snakemake.input.nfgo_conf + " \
	-params-file " + snakemake.input.parameter + " \
    -profile " + snakemake.params.profile + " \
	-with-report \
	-resume"

f = open(log_filename, 'at')
f.write("## COMMAND: "+command+"\n")
f.close()
shell(command)