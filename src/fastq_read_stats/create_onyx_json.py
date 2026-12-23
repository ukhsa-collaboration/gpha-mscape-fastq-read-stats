#!/usr/bin/env python3

"""Script and associated functions to take unclassified read QC
results and create an onyx analysis table format json file.
"""

# Imports
import argparse
import logging
import os
import sys
from pathlib import Path

import pandas as pd
from onyx import OnyxConfig, OnyxEnv
from onyx_analysis_helper import onyx_analysis_helper_functions as oa

logger = logging.getLogger(__name__)

# Set up onyx config
CONFIG = OnyxConfig(
    domain=os.environ[OnyxEnv.DOMAIN],
    token=os.environ[OnyxEnv.TOKEN],
)


# Functions
# Args and logging
def get_args():
    """Get command line arguments"""
    parser = argparse.ArgumentParser(
        prog="Create read QC analysis table",
        description="""Simple script to generate onyx analysis fields from unclassified read QC results
        """,
    )
    parser.add_argument("--climbid", "-i", type=str, required=True, help="Sample ID")
    parser.add_argument(
        "--server",
        "-s",
        type=str,
        required=True,
        choices=["mscape", "synthscape", "devscape"],
        help="Specify server code is being run on",
    )
    parser.add_argument(
        "--output",
        "-o",
        type=str,
        required=True,
        help="Folder to save downloaded files to",
    )
    parser.add_argument(
        "--readQC_file",
        "-f",
        type=str,
        required=True,
        nargs="+",
        help="Filepath(s) for read QC results. Provide one file for single-end or two files for paired-end (R1 R2).",
    )

    return parser.parse_args()


def set_up_logger(stdout_file):
    """Creates logger for component - all logging messages go to stdout
    log file, error messages also go to stderr log. If component runs
    correctly, stderr is empty.
    """
    logger = logging.getLogger()
    logger.setLevel(logging.INFO)
    formatter = logging.Formatter("[%(asctime)s] %(levelname)s: %(message)s")

    out_handler = logging.FileHandler(stdout_file, mode="a")
    out_handler.setFormatter(formatter)
    logger.addHandler(out_handler)

    return logger


def get_unclassified_results(unclass_data_files: list[Path], exitcode: int) -> (dict, int):
    """Parses one or two result_data file(s) from unclassified read QC to generate summary statistics.

    Arguments:
        unclass_data_files -- list of Path(s) to file(s) containing unclassified read QC results.
                              Provide one file for single-end, two files for paired-end.
        exitcode -- Exit code passed in from main
    Returns:
        Dictionary with combined summary statistics and per-read summaries:
          - Combined (top-level) keys are the same structure as before (column -> {stat_name: value})
          - 'unclassified_read_count' top-level key is the combined count across files
          - 'read1' (and 'read2' if provided) contain per-file summary dicts and per-file counts
        exitcode - Exit status of function, to be handled accordingly in main
    """

    if not isinstance(unclass_data_files, list):
        unclass_data_files = [unclass_data_files]

    if len(unclass_data_files) == 0:
        logging.error("No read QC files provided")
        exitcode = 1
        return None, exitcode

    if len(unclass_data_files) > 2:
        logging.error("This script supports at most two input read QC files for paired-end runs")
        exitcode = 1
        return None, exitcode

    per_read_results = {}

    for idx, file_path in enumerate(unclass_data_files):
        # Set file object and label name
        p = Path(file_path)
        label = f"r{idx + 1}"

        # Check file exits
        if not p.exists():
            logging.error(f"Read QC file not found: %s", p)
            exitcode = 1
            return None, exitcode

        # If stats file is empty, set counts to 0
        if p.stat().st_size == 0:
            per_read_results[label] = {
                "unclassified_read_count": 0,
                "unclassified_read_qc_table": file_path,
            }
        else:
            # Read in file
            readqc = pd.read_csv(p, sep="\t")
            # Calculate stats
            stats = readqc.agg(
                {
                "mean_phred_score": ["min", "max", "mean", "std", "median"],
                "read_length": ["min", "max", "mean", "std", "median"],
                "gc_content": ["min", "max", "mean", "std", "median"],
                "compression_ratio": ["min", "max", "mean", "std", "median"],
                "paired_base_complexity": ["min", "max", "mean", "std", "median"],
                }
            ).to_dict()

            # Round each aggregated statistic to three decimal places.
            stats = {
                column: {
                    stat_name: round(value, 3) if pd.notna(value) else value
                    for stat_name, value in stat_values.items()
                }
                for column, stat_values in stats.items()
            }

            # per-file unclassified count
            stats["unclassified_read_count"] = int(readqc.shape[0])
            stats["unclassified_read_qc_table"] = file_path

            per_read_results[label] = stats

    return per_read_results, exitcode

def get_headline_result(unclassified_qc_results: dict) -> str:
    """Get headline result from qc results dict, formatted based
    on whether a one or two files were provided.
    Arguments:
        unclassified_qc_results - Dict containing read statistics
    Returns:
        headline_result - Summary of results
    """
    r1 = int(
        unclassified_qc_results.get("r1", {}).get("unclassified_read_count", 0)
        )
    if "r2" in unclassified_qc_results.keys():
        r2 = int(
            unclassified_qc_results.get("r2", {}).get("unclassified_read_count", 0)
        )
        total_unclassified_reads = r1 + r2
        headline_result = (
                f"Total unclassified read count: {total_unclassified_reads} "
                f"(r1 = {r1}, r2 = {r2})"
            )
    else:
        total_unclassified_reads = r1
        headline_result = (
            f"Total unclassified read count: {total_unclassified_reads}"
            )

    return headline_result

def create_analysis_fields(
    record_id: str,
    unclassified_qc_results: dict,
    headline_result: str,
    server: str,
) -> tuple[oa.OnyxAnalysis, int]:
    onyx_analysis = oa.OnyxAnalysis()
    onyx_analysis.add_analysis_details(
        analysis_name="unclassified-read-qc",
        analysis_description="This is an analysis to perform read QC for unclassified reads",
    )
    onyx_analysis.add_package_metadata(package_name="fastq_read_stats")
    onyx_analysis.outputs = "No s3 outputs"  # ty:ignore[invalid-assignment]

    methods_fail = onyx_analysis.add_methods(methods_dict={})

    _, onyx_versions, query_exitcode = oa.get_data_and_versions_from_onyx(
        sample_id=record_id, server=server, fields=["climb_id"]
    )

    if query_exitcode == 0:
        methods_versions_fail = onyx_analysis.add_versions_to_methods(
            onyx_versions=onyx_versions,
        )
    else:
        methods_versions_fail = True

    results_fail = onyx_analysis.add_results(
        top_result=headline_result,
        results_dict=unclassified_qc_results,
    )

    onyx_analysis.add_server_records(sample_id=record_id, server_name=server)
    required_field_fail, attribute_fail = onyx_analysis.check_analysis_object(
        publish_analysis=False
    )

    if any(
        [
            methods_fail,
            methods_versions_fail,
            results_fail,
            required_field_fail,
            attribute_fail,
        ]
    ):
        exitcode = 1
    else:
        exitcode = 0

    return onyx_analysis, exitcode


# Main script
def main():
    "Main function to process unclassified read QC results ready for submission to onyx"
    args = get_args()
    exitcode = 0

    # Set up log file
    log_file = (
        Path(args.output)
        / f"{args.climbid}.unclassified.readQC.analysis_fields.log.txt"
    )
    set_up_logger(log_file)

    # Get information from unclassified read QC result files
    result_dict, exitcode = get_unclassified_results(args.readQC_file, exitcode)
    if exitcode == 1:
        logger.error("Error when getting unclassified results, exiting program")
        return exitcode

    result_summary = get_headline_result(result_dict)

    # Create onyx analysis dict
    onyx_analysis, exitcode = create_analysis_fields(
        record_id=args.climbid,
        unclassified_qc_results=result_dict,
        headline_result=result_summary,
        server=args.server,
    )

    # Exit if analysis object not made correctly
    if exitcode == 1:
        logger.error(
            "Invalid attribute in analysis fields submitted, check logs for details"
        )
        return exitcode

    # Store analysis table info in json file

    onyx_json_file = (
        Path(args.output) / f"{args.climbid}.unclassified_readQC.analysis_fields.json"
    )
    result_file = onyx_analysis.write_analysis_to_json(result_file=onyx_json_file)
    logger.info("Onyx analysis fields written to file %s", result_file)
    return 0


if __name__ == "__main__":
    sys.exit(main())
