from pathlib import Path
import logging
import random
import numpy as np

from . import populate as populate_mod
from . import rtsssumi as rt_mod
from . import pcr as pcr_mod
from . import pbccs as pbccs_mod
from . import ont as ont_mod
from . import genericseq as generic_mod
from . import visualizations as viz
from .util.shumi_logging import prepare_dict_summary
from .io.tabular import export_template_csv

logger = logging.getLogger(__name__)


def infer_sampled_molecule_count(cfg: dict, pcr_config: dict) -> int:
    sampled_molecule_count = pcr_config["sampled_molecules"]
    if sampled_molecule_count is None:
        if cfg["pbccs"] and cfg["pbccs"]["reads"]:
            sampled_molecule_count = cfg["pbccs"]["reads"] * cfg["pbccs"]["overhead"]

        if cfg["ont"] and cfg["ont"]["reads"]:
            if (sampled_molecule_count is None) or (cfg["ont"]["reads"] > sampled_molecule_count):
                sampled_molecule_count = cfg["ont"]["reads"]

        if cfg["genericseq"] and cfg["genericseq"]["reads"]:
            if (sampled_molecule_count is None) or (cfg["genericseq"]["reads"] > sampled_molecule_count):
                sampled_molecule_count = cfg["genericseq"]["reads"]

    if sampled_molecule_count is None:
        raise ValueError(
            "pcr.sampled_molecules must be set when pbccs.reads, ont.reads, "
            "and genericseq.reads are all zero or unset."
        )

    return int(sampled_molecule_count)


def run_pipeline(cfg: dict) -> None:
    """
    Run full pipeline:
    Generate population -> UMI synthesis -> PCR -> sequencing.
    Assumes cfg is safe; i.e., already passed through load_config() and interpolation.
    """

    out_dir = Path(cfg["global"].get("out_dir", "shumi_out"))
    out_dir.mkdir(parents=True, exist_ok=True)

    logger.info("Running shumi full with global args: %s", cfg["global"])

    # Miscellaneous parameters
    seed = cfg["global"]["seed"]

    np.random.seed(seed)
    random.seed(seed)

    run_id = cfg["global"]["run_id"]
    logger.info("shumi run ID: %s", run_id)

    # 1) Populate input molecules, either from a user-provided population or simulated parameters.
    #    based on provided parameters.
    pop_cfg = cfg["populate"]
    pop_cfg.update(cfg["global"])

    # Normalize molecule output paths
    population_out = pop_cfg["output"]
    if population_out is None:
        population_out = Path(f"{out_dir}/{run_id}_molecules.fasta.gz")
    else:
        population_out = Path(population_out)

    logger.info("Running shumi populate with args: %s", prepare_dict_summary(pop_cfg))

    populate_mod.run_populate(pop_cfg)

    logger.info("Population output: %s", population_out)

    # 2) Populate UMI-tagged templates from input molecules.
    umi_cfg = cfg["umi"]
    umi_cfg.update(cfg["global"])

    # Normalize cDNA/ssDNA templates output paths
    templates_out = umi_cfg["output_templates"]
    if templates_out is None:
        templates_out = Path(f"{out_dir}/templates.fasta.gz")
    else:
        templates_out = Path(templates_out)

    logger.info(f"Running shumi {umi_cfg['mode']} with args: \n%s", prepare_dict_summary(umi_cfg))

    rt_mod.run_synthesis(umi_cfg)

    logger.info("Templates output: %s", templates_out)

    # 3) Run PCR simulator on generated templates
    pcr_config = cfg["pcr"]
    pcr_config.update(cfg["global"])

    logger.info(f"Preparing for shumi pcr")
    sampled_molecule_count = infer_sampled_molecule_count(cfg, pcr_config)
    pcr_config["sampled_molecules"] = sampled_molecule_count
    logger.info("Sampled molecules: %s", sampled_molecule_count)

    molecules_out = pcr_config["output_molecules"]
    if molecules_out is None:
        molecules_out = Path(f"{out_dir}/{run_id}_pcr_molecules.fasta.gz")
    else:
        molecules_out = Path(molecules_out)

    logger.info(f"Running shumi pcr with args: %s", prepare_dict_summary(pcr_config))

    pcr_results = pcr_mod.run_pcr(pcr_config)

    logger.info("PCR molecules output: %s", molecules_out)

    # Store PCR metadata for later visualization
    pcr_metadata = {
        'metadata_full': pcr_results['metadata_full'],
        'metadata_output': pcr_results['metadata_output'],
    }

    # Generate summary visualizations
    logger.info("Generating pipeline summary visualizations...")

    viz_dir = Path(f"{out_dir}/visualizations")
    viz_dir.mkdir(parents=True, exist_ok=True)

    # Generate PCR visualizations
    viz.plot_pcr_summary(
        metadata_full=pcr_metadata['metadata_full'],
        metadata_output=pcr_metadata['metadata_output'],
        output_dir=viz_dir,
        run_id=run_id
    )

    viz.plot_length_histogram(
        lengths_list=pcr_metadata['metadata_full']['lengths'],
        output_path=viz_dir / f'{run_id}_post-pcr_lengths.png'
    )

    # 4a) Run PacBio CCS sequencing simulation on PCR molecules

    pbccs_config = cfg["pbccs"]
    pbccs_config.update(cfg["global"])
    pbccs_results = {"read_template_counts": dict()}
    if pbccs_config["reads"] is not None and pbccs_config["reads"] > 0:
        logger.info(f"Running shumi pbccs with args: %s", prepare_dict_summary(pbccs_config))

        # Run PacBio CCS simulation
        pbccs_results = pbccs_mod.run_pbccs(pbccs_config)

        ccs_produced = pbccs_results["ccs_produced"]
        read_template_counts = pbccs_results["read_template_counts"]

        # Generate PCR-to-sequencing comparison if sequencing was performed
        if ccs_produced and read_template_counts:
            viz.plot_pcr_to_reads_comparison(
                pcr_counts=pcr_metadata['metadata_full']['template_counts'],
                read_counts=read_template_counts,
                output_path=viz_dir / f'{run_id}_pcr_to_ccs.png'
            )

        logger.info("PacBio CCS output: %s", pbccs_config["output_fastq"])
        logger.info("PacBio CCS reads produced: %s", pbccs_results['ccs_produced'])

    # 4b) Run ONT sequencing simulation on PCR molecules

    ont_config = cfg.get("ont")
    ont_config.update(cfg["global"])
    ont_results = {"read_template_counts": dict()}
    if ont_config["reads"] is not None and ont_config["reads"] > 0:

        logger.info(f"Running shumi ont with args: %s", prepare_dict_summary(ont_config))

        # Run ONT simulation
        ont_results = ont_mod.run_ont(ont_config)

        # Assess template sampling and save figure
        if ont_results['read_template_counts']:
            logger.info(f"Preparing ONT sampling figure...")
            viz.plot_pcr_to_reads_comparison(
                pcr_counts=pcr_metadata['metadata_full']['template_counts'],
                read_counts=ont_results['read_template_counts'],
                output_path=viz_dir / f'{run_id}_pcr_to_ont.png'
            )
            logger.info(f"Finished preparing ONT sampling figure")

        logger.info("ONT output: %s", ont_config['output_fastq'])
        logger.info("ONT reads produced: %s", ont_results['reads_produced'])

    # 4c) Run genericseq sequencing simulation on PCR molecules

    genericseq_config = cfg.get("genericseq")
    genericseq_config.update(cfg["global"])
    genericseq_results = {"read_template_counts": dict()}
    if genericseq_config["reads"] is not None and genericseq_config["reads"] > 0:
        logger.info("Running shumi genericseq with args: %s", prepare_dict_summary(genericseq_config))

        genericseq_results = generic_mod.run_generic(genericseq_config)

        if genericseq_results["read_template_counts"]:
            logger.info("Preparing genericseq sequencing sampling figure...")
            viz.plot_pcr_to_reads_comparison(
                pcr_counts=pcr_metadata['metadata_full']['template_counts'],
                read_counts=genericseq_results['read_template_counts'],
                output_path=viz_dir / f'{run_id}_pcr_to_genericseq.png'
            )
            logger.info("Finished preparing genericseq sequencing sampling figure")

        logger.info("Genericseq sequencing output: %s", genericseq_config["output_fastq"])
        logger.info("Genericseq sequencing reads produced: %s", genericseq_results["reads_produced"])

    # Export CSV of molecule counts for each template loaded into PCR
    csv_path = out_dir / f"{run_id}_template_summary.csv"
    export_template_csv(
        pcr_metadata=pcr_metadata,
        template_representation=pcr_results['template_representation_per_cycle'],
        pbccs_read_counts=pbccs_results["read_template_counts"],
        ont_read_counts=ont_results['read_template_counts'],
        genericseq_read_counts=genericseq_results["read_template_counts"],
        output_path=csv_path,
        run_id=run_id
    )

    logger.info("shumi full complete.")
