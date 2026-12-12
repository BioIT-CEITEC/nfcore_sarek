import os
import ast
import pandas as pd
import json
import re
from snakemake.utils import min_version

min_version("5.18.0")
configfile: "config.json"

GLOBAL_REF_PATH = config["globalResources"]
GLOBAL_TMPD_PATH = config["globalTmpdPath"]
# The task directory: where this Snakefile lives. workflow.basedir would be where snakemake was
# started from instead, which is not the same thing when the launcher runs it from elsewhere.
WORKDIR = os.path.abspath(os.path.dirname(workflow.snakefile))

os.makedirs(GLOBAL_TMPD_PATH, exist_ok=True)

##### BioRoot utilities #####
module BR:
    snakefile: github("BioIT-CEITEC/bioroots_utilities", path="bioroots_utilities.smk",branch="master")
    config: config

use rule * from BR as other_*

##### Config processing #####

sample_tab = BR.load_sample()

read_pair_tags = BR.set_read_pair_qc_tags() # ["SE"] / ["R1", "R2]
pair_tag = BR.set_read_pair_tags() # [""] / ["_R1", "_R2"]
paired = BR.set_paired_tags() # "SE" / "PE"

config = BR.load_organism()

##### Prepare samplesheet #####

SAMPLESHEET_PATH = "samplesheet.csv"
# sarek's own column set and order (sarek assets/schema_input.json)
SAMPLESHEET_COLUMNS = ["patient", "sex", "status", "sample", "lane", "fastq_1", "fastq_2"]
FASTQ_DIR = os.path.join(WORKDIR, "raw_fastq")  # the staged FASTQs sit next to this Snakefile


def samplesheet_value(row, column):
    """One field of one sample_tab row, as a string ready for the CSV."""
    sample_name = str(row["sample_name"])

    if column == "sample":
        return sample_name

    if column in ("fastq_1", "fastq_2"):  # os.path separators, so render this on Linux: the CSV is read on the cluster
        if column == "fastq_1":
            return os.path.join(FASTQ_DIR, sample_name + pair_tag[0] + ".fastq.gz")
        if len(pair_tag) == 1:  # single end, fastq_2 has to stay empty
            return ""
        return os.path.join(FASTQ_DIR, sample_name + pair_tag[1] + ".fastq.gz")

    value = row.get(column)
    if pd.isna(value) or str(value).strip() == "":
        # Columns sample_tab may not carry at all; the defaults sarek itself falls back to.
        return {"patient": sample_name, "sex": "NA", "status": "0", "lane": "lane_1"}[column]
    if column == "status":  # the integer 0 = normal / 1 = tumor sarek expects
        return str(int(float(value)))
    return str(value)


def write_samplesheet(path = SAMPLESHEET_PATH):
    """Renders sample_tab into the CSV handed to sarek's --input, one row per sample."""
    # newline="" keeps LF endings: a \r would be read as part of the last fastq path on the cluster.
    with open(path, "w", newline="") as samplesheet:
        samplesheet.write(",".join(SAMPLESHEET_COLUMNS) + "\n")
        for _, row in sample_tab.iterrows():
            samplesheet.write(",".join(samplesheet_value(row, column) for column in SAMPLESHEET_COLUMNS) + "\n")
    print("wrote " + path + " for " + ", ".join(sample_tab.sample_name))


write_samplesheet()

##### Prepare missing parameters #####

config["input"] = os.path.join(WORKDIR,"samplesheet.csv")
config["output"] = os.path.join(WORKDIR,"sarek_output")
config["outdir"] = config["output"]
config["cf_coeff"] = ast.literal_eval(config["cf_coeff"])

# The empties these set used to spell out ("" , 0, the word "null") are all listed in KEY_TO_NULL now, so
# param_value_null marks them for params.yaml and config is left as the GUI sent it. One rule cannot be a key list,
# because it depends on a second key: a base skip is only ever read next to a UMI length — fastp takes the two
# together — so with no UMI to skip after, the skip goes. None is the empty param_value_null reads, NULL not being
# defined yet at this point in the file.
if config["umi_base_skip"] == 0 and config["umi_length"] == 0:
    config["umi_base_skip"] = None

config["igenomes_base"] = os.path.join(GLOBAL_REF_PATH,"references","igenomes")
config["vep_cache"] = os.path.join(GLOBAL_REF_PATH,"references","igenomes","annotation-cache","vep_cache")
config["snpeff_cache"] = os.path.join(GLOBAL_REF_PATH,"references","igenomes","annotation-cache","snpeff_cache")
if not config["use_igenome"]:
    config["fasta"] = config["organism_fasta"]
    config["fasta_fai"] = config["organism_fasta"] + ".fai"
    config["genome"] = ""



##### Prepare params.yaml #####

PARAMS_PATH = "params.yaml"
# params.yaml comes straight out of the task config.json: the launcher flattens gui_params.primary + .detailed
# into it, so config already holds every sarek flag, in schema order, in its schema's JSON type. Everything the
# GUI did not put there has to be named to be left out — config carries the launcher's own bookkeeping and,
# after BR.load_organism() above, the reference paths on top of the parameters. A key the launcher starts
# sending later ends up in params.yaml until it is listed below; Nextflow only warns about params no process
# reads, so the symptom is a cluttered -params-file, not a failed run.
NOT_SAREK_PARAMS = [
    # The launcher's bookkeeping; the samples go to samplesheet.csv instead.
    "task_name", "entity_name", "is_paired", "samples", "sarek_input_prefix",
    # Reference choice: sarek_version pins the revision for nextflow-go, organism/assembly pick the reference
    # (sarek gets --genome / fasta paths in the rule), lib_ROI only names a target BED, turned into `intervals` below.
    "sarek_version", "organism", "assembly", "lib_ROI", "profile",
    # Cluster plumbing, and the credentials: a stray key here just shows up quoted in sarek's own pipeline report.
    "globalResources", "globalTmpdPath", "globalTaskPath", "computing_type",
    "Filesender_credential_file", "S3_credential_file", "aws_id", "aws_key",
    # BioRoots' own lookups; the organism_* reference paths are caught by prefix below.
    "reference", "reference_dir", "species_name", "species", "release", "material", "tooldir",
]
# BR.load_organism()'s reference paths. The rule passes on to sarek the few it actually asked for, explicitly.
NOT_SAREK_PREFIXES = ("organism_",)


def is_sarek_param(key, value):
    """False for the keys config carries on top of the sarek flags, listed above."""
    if key in NOT_SAREK_PARAMS or key.startswith(NOT_SAREK_PREFIXES):
        return False
    return not isinstance(value, (dict, list, tuple))  # nothing nested is a sarek flag


# Params sarek must see in params.yaml even when the GUI left them empty: a key simply absent leaves sarek on its own
# default, while `key: null` is what switches that default off. The list is every key a reference 3.12 run reports as
# null that the GUI can also send (workflow.config.json), whatever type that schema leaves it empty in: "" for the
# strings, 0 for umi_length (sarek's own schema rejects it, minimum 1), the word null for the umi_location enum's
# "nothing" choice. Order is free here — params.yaml keeps config's, this is only a membership test.
#
# Stay out of this list with any key whose 0 is a real value. clip_r1, clip_r2, three_prime_clip_r1,
# three_prime_clip_r2, cf_contamination, cf_mincov and cf_minqual are 0 and not null in that same run, and
# param_value_null reads a 0 here as an empty.
KEY_TO_NULL = [
    # Tools, and the UMI options that only mean something together with one.
    "tools", "skip_tools", "umi_read_structure", "umi_location", "umi_length", "umi_base_skip", "umi_tag",
    # Trim/split reference files, aligner and duplicate-marking options.
    "bbsplit_fasta_list", "bbsplit_index", "use_gatk_spark", "seq_center", "markduplicates_pixel_distance",
    # Copy number: ASCAT, Control-FREEC and CNVkit inputs.
    "ascat_ploidy", "ascat_purity", "cf_window", "cnvkit_reference",
    # Varlociraptor scenarios and event files.
    "varlociraptor_scenario_tumor_only", "varlociraptor_scenario_somatic", "varlociraptor_scenario_germline",
    "varlociraptor_events_tumor_only", "varlociraptor_events_somatic", "varlociraptor_events_germline",
    # VCF post-processing.
    "bcftools_annotations", "bcftools_annotations_tbi", "bcftools_columns", "bcftools_header_lines",
    "snpsift_databases",
    # Annotation caches and databases VEP and SnpSift are pointed at.
    "condel_config", "dbnsfp", "dbnsfp_tbi", "dbnsfp_consequence", "mastermind_file", "phenotypes_file",
    "phenotypes_file_tbi", "phenotypes_include_types", "vep_spliceai", "vep_spliceregion", "spliceai_snv",
    "spliceai_snv_tbi", "spliceai_indel", "spliceai_indel_tbi",
    # Cache location and report options.
    "outdir_cache", "email", "multiqc_title", "multiqc_methods_description",
]
# What reads as unset for the keys above, once numbers are handled separately: "" and 0 as the GUI schema sends
# them, and the "null" an enum spells out when it has no other nothing to offer.
EMPTY_VALUES = ("", "0", "null")
# Marks the params to write out bare as YAML `null`. Kept apart from None, which param_value returns for anything
# unset and sarek_params leaves out: here the key itself has to survive into params.yaml. Not a string either, the
# GUI sends the literal "null" as a value of its own for some enums (umi_location).
NULL = object()


def param_value_null(key, value):
    """The value for `key`, with an empty marked NULL for the keys sarek wants as an explicit null.

    None is in here too: the Snakefile above already uses it to say "unset" about these keys, and for them that is
    the same empty the GUI left, not a key to drop. bool is skipped — False == 0 in python, and False is an answer.
    """
    if key not in KEY_TO_NULL or isinstance(value, bool):
        return value
    if value is None or (isinstance(value, (int, float)) and value == 0):
        return NULL
    return NULL if str(value).strip() in EMPTY_VALUES else value


def param_value(value):
    """One param's value as config gives it: only empties need weeding, the GUI sends the schema's JSON type."""
    if value is NULL:
        return NULL  # param_value_null has already decided this one
    if value is None or (isinstance(value, str) and value.strip() == ""):
        return None  # unset: leave it out and let sarek use its own value
    if isinstance(value, bool):  # before int, bool is an int in python
        return value
    if isinstance(value, (int, float)):
        return value
    return str(value).strip()


# Where the GUI schema's own cache defaults point (workflow.config.json): the public annotation caches on AWS.
# Nextflow probes any s3:// param from the head pod's JVM before the run starts, and the proxies set in the
# *.config files reach task containers only, so those defaults cost a connect timeout per cache here. Only that
# prefix is rewritten: an s3:// path someone set on purpose — their own object store, say — stays as it was set.
CACHE_DEFAULT_PREFIX = "s3://annotation-cache/"
# The same caches on pvs-resources, which nextflow-go mounts at /mnt/data/resources (see the rule's -v flags).
CACHE_LOCAL_PATHS = {
    "snpeff_cache": "/mnt/data/resources/references/igenomes/Homo_sapiens/annotation-cache/snpeff_cache",
    "vep_cache": "/mnt/data/resources/references/igenomes/Homo_sapiens/annotation-cache/vep_cache",
}


def localise_cache(key, value):
    """An annotation cache the GUI took from the schema defaults, as its path on the resources PVC; else as given."""
    if isinstance(value, str) and value.strip().startswith(CACHE_DEFAULT_PREFIX):
        return CACHE_LOCAL_PATHS.get(key, value)
    return value


def sarek_params():
    """{param: value} for -params-file; keys, order and types are config's, which are the GUI schema's."""
    params = {}
    for key, value in config.items():
        if not is_sarek_param(key, value):
            continue
        value = localise_cache(key, value)
        value = param_value_null(key, value)
        value = param_value(value)
        if value is not None:
            params[key] = value

    # lib_ROI is the GUI's name for a panel/WES BED; sarek wants the BED itself in `intervals`, plus
    # `wes` so the targeted sequencing flags are set. Only BioRoots knows the path (load_organism above).
    # Check the value, not just the key: load_organism builds a DNA_ROI/<lib_ROI>/ path for any lib_ROI, and
    # "wgs" names no panel — pointing sarek at that BED would run a WGS sample as a targeted one.
    dna_panel = config.get("organism_dna_panel")
    if dna_panel and config.get("lib_ROI") not in (None, "", "wgs"):
        params.setdefault("intervals", dna_panel)  # an explicit `intervals` from the GUI wins
        params["wes"] = True
    return params


def yaml_value(value):
    """One YAML scalar: bools and numbers bare, everything else quoted so paths and commas stay data."""
    if value is NULL:
        return "null"  # bare, so nextflow-go reads a null and not the four letters
    if isinstance(value, bool):  # before int, bool is an int in python
        return "true" if value else "false"
    if isinstance(value, (int, float)):
        return str(value)
    return '"' + str(value).replace("\\", "\\\\").replace('"', '\\"') + '"'


def write_params(path = PARAMS_PATH):
    """Renders sarek_params() into the YAML handed to nextflow-go's -params-file, in config's own order."""
    params = sarek_params()
    # newline="" keeps LF endings, as in the samplesheet: the file is read on the cluster.
    with open(path, "w", newline="") as params_file:
        params_file.write("# Generated by the Snakefile from config.json, do not edit.\n")
        params_file.writelines(key + ": " + yaml_value(params[key]) + "\n" for key in params)
    print("wrote " + path + " with " + str(len(params)) + " parameters")


write_params()

###### Update nfgo_conf.config ######

NFGO_CONF_PATH = "nfgo_conf.config"
SCRATCH_BASE = "/mnt/data/scratch"  # pvc-scratch, as nextflow-go sees it inside the head pod
# One set of nextflow directories per task: workDir holds the cached work `-resume` reads, so a shared one means a
# task can pick up another task's work; launchDir/projectDir are where it lands sarek, and collide the same way.
# Forward slashes are literal here — the file is read on the cluster, so os.path (backslashes on Windows) is not
# the joiner to use, and the path stays a string nextflow-go itself reads.
TASK_SCRATCH = SCRATCH_BASE + "/" + str(config["task_name"]).strip()
SCRATCH_KEYS = ("workDir", "launchDir", "projectDir")
# One of the three keys, its value quoted either way, with the old base still in front of the directory name.
SCRATCH_PATH = re.compile(
    r'^(\s*(?:' + "|".join(SCRATCH_KEYS) + r')\s*=\s*)(["\'])' + re.escape(SCRATCH_BASE) + r'(/[^"\']*)\2(\s*)$')
# The same three keys read back once nfgo_scratch_line has had them: key, quote, and the directory name under
# TASK_SCRATCH. Requiring TASK_SCRATCH in front of it is what keeps a key the rewrite missed — the WARNING below,
# a base renamed in the config — from being created as the shared directory it still points at.
SCRATCH_VALUE = re.compile(
    r'^\s*(' + "|".join(SCRATCH_KEYS) + r')\s*=\s*(["\'])' + re.escape(TASK_SCRATCH) + r'(/[^"\']*)\2\s*$')


def nfgo_scratch_line(line):
    """One line of nfgo_conf.config, with the task name spliced into the scratch path when it sets one.

    Only the last segment of the old value (temp, launch, project) is kept, which makes this safe to run on its own
    output: the Snakefile is parsed on every invocation, -resume runs included, so a second pass must not nest the
    task name again — and a renamed task replaces its predecessor's path instead of keeping it.
    """
    match = SCRATCH_PATH.match(line)
    if not match:
        return line
    key, quote, tail, eol = match.groups()
    return key + quote + TASK_SCRATCH + "/" + tail.rsplit("/", 1)[-1] + quote + eol


def make_scratch_dirs(lines):
    """mkdir -p the scratch directories the patched config points at; returns {key: path} of the ones it made.

    The names come off the patched lines, not off SCRATCH_KEYS: the directories are temp, launch and project, so a
    leaf renamed in nfgo_conf.config is still created under its own name.
    """
    if not os.path.isdir(SCRATCH_BASE):
        # pvc-scratch is mounted by the head pod (nfgo_conf.config's k8s.pod), not necessarily by whatever parses
        # this Snakefile; on a machine without it os.makedirs would build E:\mnt\data\scratch\... instead. The
        # directories then have to be made cluster-side, by something that does mount the claim.
        print("NOTE: " + SCRATCH_BASE + " is not mounted here: create " + TASK_SCRATCH + " on the cluster instead.")
        return {}
    dirs = {}
    for line in lines:
        match = SCRATCH_VALUE.match(line)
        if match:
            path = TASK_SCRATCH + match.group(3)
            os.makedirs(path, exist_ok=True)
            print("created " + path)
            dirs[match.group(1)] = path
    return dirs


def write_nfgo_conf(path = NFGO_CONF_PATH):
    """Patches the scratch paths of nfgo_conf.config in place, so nextflow-go works under this task's own directory.

    Also creates the directories it just pointed the config at, and hands back {key: path}: rule nextflow_go_run
    needs workDir out of here, because nextflow-go's -w beats the -C config.
    """
    # newline="" on both sides leaves the file's own line endings alone: it is read on the cluster.
    with open(path, "r", newline="") as conf_file:
        lines = conf_file.readlines()
    updated = [nfgo_scratch_line(line) for line in lines]
    patched = sum(1 for line in lines if SCRATCH_PATH.match(line))
    if patched != len(SCRATCH_KEYS):  # a base or key renamed in the config: the paths would stay shared, silently
        # ASCII only: this has to survive a C-locale console on the launcher's node.
        print("WARNING: patched " + str(patched) + " of " + str(len(SCRATCH_KEYS)) +
              " scratch paths in " + path + ": is " + SCRATCH_BASE + " still the base?")
    # Rewritten only when something changed: this file is an input of rule nextflow_go_run, so touching it on every
    # parse would leave a finished sarek run looking out of date.
    if updated != lines:
        with open(path, "w", newline="") as conf_file:
            conf_file.writelines(updated)
    print("wrote " + path + " with " + TASK_SCRATCH + " for " + ", ".join(SCRATCH_KEYS))
    return make_scratch_dirs(updated)


# The directories nextflow-go will be told to use, and its workDir for the rule: see write_nfgo_conf's docstring.
NFGO_SCRATCH_DIRS = write_nfgo_conf()

##### Wildcards #####

wildcard_constraints:
    sample = "|".join(sample_tab.sample_name),
    read_pair_tag = "(_R.)?"

##### Target rules #####
rule all:
    input:  "sarek_output/pipeline_info/pipeline_report.html",
            "sarek_output/pipeline_info/pipeline_report.txt",
            "sarek_output/pipeline_info/software_versions.yml",
            "sarek_output/multiqc/multiqc_report.html"

##### Modules #####

include: "rules/nextflow-go-sarek.smk"

##### BioRoot utilities - prepare reference #####
module PR:
    snakefile: github("BioIT-CEITEC/bioroots_utilities", path="prepare_reference.smk",branch="master")
    config: config

use rule * from PR as prepref_*