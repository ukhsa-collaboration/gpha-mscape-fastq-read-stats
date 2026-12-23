# Changelog

## v3.0.0 - Handle empty stats files when building onyx json
Backwards incompatible removal of --readQC_result arg from create_onyx_json
and refactor of how empty stats files are handled.

### Added
- get_headline_result() function added to create_onyx_json to
  summarise results for single and paired end inputs.
- Tests and fixtures for get_headline_result()
- Logging messages for incorrect inputs to get_unclassified_results()
- Logic for handling empty files in get_unclassified_results()

### Changed
- Changed get_unclassified_results error handling. Errors no longer raised
  but instead logged and propagated back to main to trigger early exit of
  script with exitcode of 1.
- Updated existing tests for refactor and new error handling.

## Removed
- readQC_result argument removed from create_onyx_json script
- Headline result logic removed from create_analysis_fields()

---

## v2.1.0 - December 2026

### Added

None

### Changed

`fastq_read_stats` now exits gracefully if given an empty fastq.gz file as input.

No output will be printed to the standard out.

`fastq_read_statsMP` retains the original behaviour of throwing an error if an empty fastq.gz file is provided.

### Removed

None

## v2.0.0 - Add correct package metadata when building onyx json

Backwards incompatible removal of "--pipeline-info" CLI arg from create_onyx_json

### Added

- Package metadata now added using add_package_metadata() to get fastq_reads_stats
  version info.

### Changed

- Version moved from fastq_reads_stats.py to __init__.py
- Updated tests in test_create_onyx_json to reflect changes in retrieving package metadata

### Removed

- "--pipeline-info" command from CLI args
- make_pipeline_dict() from create_onyx_json
- Tests for make_pipeline_dict()
- Setting pipeline version information in onyx analysis from pipeline_info

### Fixed

- Bumped python to 3.14 in Dockerfile, pyproject.toml and test-build.yml

---

## v1.0.0 - November 2026

### Added

- Function to round summary statisitcs in analysis table to 3 decimal places
- Addition of a unit test for this function
- CHANGELOG.md
- Docker files

## Unreleased - October 2026

### Added

- Added create_onyx_json to generate an Onyx analysis-fields JSON file from unclassified read-QC results.
- Added support for per-read summaries for both single-end and paired-end inputs.
- Added end-to-end tests for JSON generation with single-end and paired-end inputs.
- Added a Dockerfile for installing and running the Python application.
- 
### Changed

- Updated the Onyx JSON-generation command to write the JSON file by default, rather than choosing between JSON storage and direct test/production Onyx writes.
- Improved paired-end read-count handling and the headline result.
- Return per-read results directly from the summary function.
- Updated package requirements and entry points for the Onyx JSON-generation tool.
- Expanded the README with command-line usage and example Onyx output.
- Refactored and cleaned up tests, including use of temporary test paths.

### Notes

- The FASTQ statistics tools version was updated to 0.2.0.
