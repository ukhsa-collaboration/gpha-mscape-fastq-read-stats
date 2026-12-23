import json
from pathlib import Path

import pandas as pd
import pytest

import fastq_read_stats.create_onyx_json as qc


def make_qc_tsv(path: Path, n_rows: int = 2):
    df = pd.DataFrame(
        {
            "mean_phred_score": [30 + i for i in range(n_rows)],
            "read_length": [100 + i * 10 for i in range(n_rows)],
            "gc_content": [0.5 + (i * 0.05) for i in range(n_rows)],
            "compression_ratio": [1.0 + (i * 0.1) for i in range(n_rows)],
            "paired_base_complexity": [0.2 + (i * 0.05) for i in range(n_rows)],
        }
    )
    df.to_csv(path, sep="\t", index=False)
    return path


def test_get_unclassified_results_single_end(tmp_path):
    tmp = tmp_path / "tmp_test_single.tsv"
    make_qc_tsv(tmp, n_rows=2)

    result, exitcode = qc.get_unclassified_results([tmp], 0)

    assert exitcode == 0
    assert "r1" in result
    assert "r2" not in result
    assert result["r1"]["unclassified_read_count"] == 2
    assert "mean_phred_score" in result["r1"]
    assert "read_length" in result["r1"]


def test_get_unclassified_results_paired_end(tmp_path):
    r1 = tmp_path / "tmp_test_r1.tsv"
    r2 = tmp_path / "tmp_test_r2.tsv"
    make_qc_tsv(r1, n_rows=2)
    make_qc_tsv(r2, n_rows=3)

    result, exitcode = qc.get_unclassified_results([r1, r2], 0)

    assert exitcode == 0
    assert "r1" in result
    assert "r2" in result
    assert result["r1"]["unclassified_read_count"] == 2
    assert result["r2"]["unclassified_read_count"] == 3
    assert "unclassified_read_count" not in result

    r1.unlink(missing_ok=True)
    r2.unlink(missing_ok=True)


def test_get_unclassified_results_raises_for_missing_file(caplog):
    missing = Path("this_file_does_not_exist.tsv")

    result, exitcode = qc.get_unclassified_results([missing], 0)

    assert result is None
    assert exitcode == 1
    assert "Read QC file not found: this_file_does_not_exist.tsv" in caplog.text


def test_get_unclassified_results_raises_for_more_than_two_files(caplog):
    files = [Path("a.tsv"), Path("b.tsv"), Path("c.tsv")]

    for f in files:
        make_qc_tsv(f, n_rows=1)

    result, exitcode = qc.get_unclassified_results(files, 0)

    assert result is None
    assert exitcode == 1
    assert (
        "This script supports at most two input read QC files for paired-end runs"
        in caplog.text
    )


@pytest.fixture
def result_dict_single_end():
    result_dict = {
        "r1": {
            "unclassified_read_count": 0,
            "unclassified_read_qc_table": "/path/to/file",
        }
    }
    return result_dict


@pytest.fixture
def result_dict_paired_end():
    result_dict = {
        "r1": {
            "unclassified_read_count": 10,
            "unclassified_read_qc_table": "/path/to/file",
        },
        "r2": {
            "unclassified_read_count": 0,
            "unclassified_read_qc_table": "/path/to/file",
        },
    }

    return result_dict


@pytest.mark.parametrize(
    "results_dict,expected_headline_result",
    [
        ("result_dict_single_end", "Total unclassified read count: 0"),
        (
            "result_dict_paired_end",
            "Total unclassified read count: 10 (r1 = 10, r2 = 0)",
        ),
    ],
)
def test_get_headline_result(results_dict, expected_headline_result, request):
    results_dict = request.getfixturevalue(results_dict)
    headline_result = qc.get_headline_result(results_dict)

    assert headline_result == expected_headline_result


def test_create_analysis_fields_single_end_headline(monkeypatch):
    class FakeOnyxAnalysis:
        def __init__(self):
            self.pipeline_name = None
            self.pipeline_version = None
            self.pipeline_url = None
            self.outputs = None

        def add_analysis_details(self, **kwargs):
            pass

        def add_methods(self, methods_dict):
            return False

        def add_versions_to_methods(self, onyx_versions):
            return False

        def add_results(self, top_result, results_dict):
            assert top_result == "Total unclassified read count: 2"
            return False

        def add_server_records(self, **kwargs):
            pass

        def add_package_metadata(self, package_name):
            assert package_name == "fastq_read_stats"

        def check_analysis_object(self, publish_analysis=False):
            return (False, False)

        def write_analysis_to_json(self, result_file):
            return result_file

    monkeypatch.setattr(qc.oa, "OnyxAnalysis", FakeOnyxAnalysis)
    monkeypatch.setattr(
        qc.oa,
        "get_data_and_versions_from_onyx",
        lambda sample_id, server, fields: (None, {}, 0),
    )

    result_dict = {
        "unclassified_read_count": 2,
        "r1": {"unclassified_read_count": 2},
    }

    analysis, exitcode = qc.create_analysis_fields(
        record_id="SAMPLE1",
        unclassified_qc_results=result_dict,
        headline_result="Total unclassified read count: 2",
        server="devscape",
    )

    assert isinstance(analysis, FakeOnyxAnalysis)
    assert exitcode == 0


def test_create_analysis_fields_paired_end_headline_non_equal(monkeypatch):
    class FakeOnyxAnalysis:
        def __init__(self):
            self.pipeline_name = None
            self.pipeline_version = None
            self.pipeline_url = None
            self.outputs = None

        def add_analysis_details(self, **kwargs):
            pass

        def add_methods(self, methods_dict):
            return False

        def add_versions_to_methods(self, onyx_versions):
            return False

        def add_results(self, top_result, results_dict):
            assert top_result == "Total unclassified read count: 5 (r1 = 2, r2 = 3)"
            return False

        def add_server_records(self, **kwargs):
            pass

        def add_package_metadata(self, package_name):
            assert package_name == "fastq_read_stats"

        def check_analysis_object(self, publish_analysis=False):
            return (False, False)

    monkeypatch.setattr(qc.oa, "OnyxAnalysis", FakeOnyxAnalysis)
    monkeypatch.setattr(
        qc.oa,
        "get_data_and_versions_from_onyx",
        lambda sample_id, server, fields: (None, {}, 0),
    )

    result_dict = {
        "r1": {"unclassified_read_count": 2},
        "r2": {"unclassified_read_count": 3},
    }

    analysis, exitcode = qc.create_analysis_fields(
        record_id="SAMPLE1",
        unclassified_qc_results=result_dict,
        headline_result="Total unclassified read count: 5 (r1 = 2, r2 = 3)",
        server="devscape",
    )

    assert isinstance(analysis, FakeOnyxAnalysis)
    assert exitcode == 0


def test_create_analysis_fields_paired_end_headline_equal(monkeypatch):
    class FakeOnyxAnalysis:
        def __init__(self):
            self.pipeline_name = None
            self.pipeline_version = None
            self.pipeline_url = None
            self.outputs = None

        def add_analysis_details(self, **kwargs):
            pass

        def add_methods(self, methods_dict):
            return False

        def add_versions_to_methods(self, onyx_versions):
            return False

        def add_results(self, top_result, results_dict):
            assert top_result == "Total unclassified read count: (r1 = 2, r2 = 2)"
            return False

        def add_server_records(self, **kwargs):
            pass

        def add_package_metadata(self, package_name):
            assert package_name == "fastq_read_stats"

        def check_analysis_object(self, publish_analysis=False):
            return (False, False)

    monkeypatch.setattr(qc.oa, "OnyxAnalysis", FakeOnyxAnalysis)
    monkeypatch.setattr(
        qc.oa,
        "get_data_and_versions_from_onyx",
        lambda sample_id, server, fields: (None, {}, 0),
    )

    result_dict = {
        "r1": {"unclassified_read_count": 2},
        "r2": {"unclassified_read_count": 2},
    }

    analysis, exitcode = qc.create_analysis_fields(
        record_id="SAMPLE1",
        unclassified_qc_results=result_dict,
        headline_result="Total unclassified read count: (r1 = 2, r2 = 2)",
        server="devscape",
    )

    assert isinstance(analysis, FakeOnyxAnalysis)
    assert exitcode == 0


def test_main_store_onyx_writes_json(monkeypatch, tmp_path):
    output_dir = tmp_path / "output"
    output_dir.mkdir(parents=True, exist_ok=True)

    qcf = tmp_path / "qc.tsv"
    make_qc_tsv(qcf, n_rows=2)

    args = {
        "climbid": "SAMPLE_TEST",
        "server": "devscape",
        "output": str(output_dir),
        "readQC_file": [str(qcf)],
    }

    monkeypatch.setattr(qc, "get_args", lambda: type("Args", (), args)())
    monkeypatch.setattr(qc, "set_up_logger", lambda *args, **kwargs: None)

    class FakeOnyxAnalysis:
        def __init__(self):
            self.pipeline_name = None
            self.pipeline_version = None
            self.pipeline_url = None
            self.outputs = None

        def add_analysis_details(self, **kwargs):
            pass

        def add_methods(self, methods_dict):
            return False

        def add_versions_to_methods(self, onyx_versions):
            return False

        def add_results(self, top_result, results_dict):
            return False

        def add_server_records(self, **kwargs):
            pass

        def add_package_metadata(self, package_name):
            assert package_name == "fastq_read_stats"

        def check_analysis_object(self, publish_analysis=False):
            return (False, False)

        def write_analysis_to_json(self, result_file):
            result_file = Path(result_file)
            result_file.parent.mkdir(parents=True, exist_ok=True)
            with open(result_file, "w") as fh:
                json.dump({"status": "ok"}, fh)
            return str(result_file)

    monkeypatch.setattr(qc.oa, "OnyxAnalysis", FakeOnyxAnalysis)
    monkeypatch.setattr(
        qc.oa,
        "get_data_and_versions_from_onyx",
        lambda sample_id, server, fields: (None, {}, 0),
    )

    rc = qc.main()

    assert rc == 0
    out_json = output_dir / "SAMPLE_TEST.unclassified_readQC.analysis_fields.json"
    assert out_json.exists()

    with open(out_json, "r") as fh:
        data = json.load(fh)
    assert data["status"] == "ok"


def test_set_up_logger_creates_log_file(tmp_path):
    log_file = tmp_path / "test.log"

    logger = qc.set_up_logger(log_file)

    assert logger is not None
    assert log_file.exists()

    logger.info("hello logger")

    contents = log_file.read_text()
    assert "hello logger" in contents


def test_main_reads_false_branch_and_returns_fallback(monkeypatch, tmp_path, caplog):
    output_dir = tmp_path / "output"
    output_dir.mkdir(parents=True, exist_ok=True)

    args = {
        "climbid": "SAMPLE_FALSE",
        "server": "devscape",
        "output": str(output_dir),
        "readQC_file": [],
    }

    monkeypatch.setattr(qc, "get_args", lambda: type("Args", (), args)())
    monkeypatch.setattr(qc, "set_up_logger", lambda *a, **k: None)

    class FakeOnyxAnalysis:
        def __init__(self):
            self.pipeline_name = None
            self.pipeline_version = None
            self.pipeline_url = None
            self.outputs = None

        def add_analysis_details(self, **kwargs):
            pass

        def add_methods(self, methods_dict):
            return False

        def add_versions_to_methods(self, onyx_versions):
            return False

        def add_results(self, top_result, results_dict):
            return False

        def add_server_records(self, **kwargs):
            pass

        def add_package_metadata(self, package_name):
            assert package_name == "fastq_read_stats"

        def check_analysis_object(self, publish_analysis=False):
            return (False, False)

        def write_analysis_to_json(self, result_file):
            path = Path(result_file)
            path.parent.mkdir(parents=True, exist_ok=True)
            with open(path, "w") as fh:
                json.dump({"status": "fallback"}, fh)
            return str(path)

    monkeypatch.setattr(qc.oa, "OnyxAnalysis", FakeOnyxAnalysis)
    monkeypatch.setattr(
        qc.oa,
        "get_data_and_versions_from_onyx",
        lambda sample_id, server, fields: (None, {}, 0),
    )

    exitstatus = qc.main()

    assert exitstatus == 1
    assert "Error when getting unclassified results, exiting program" in caplog.text
    assert "No read QC files provided" in caplog.text


def test_main_creates_output_dir_if_missing(monkeypatch, tmp_path):
    output_dir = tmp_path / "new_output"
    assert not output_dir.exists()

    qcf = tmp_path / "qc.tsv"
    make_qc_tsv(qcf, n_rows=2)

    args = {
        "climbid": "SAMPLE_OUTDIR",
        "server": "devscape",
        "output": str(output_dir),
        "readQC_file": [str(qcf)],
    }

    monkeypatch.setattr(qc, "get_args", lambda: type("Args", (), args)())
    monkeypatch.setattr(qc, "set_up_logger", lambda *a, **k: None)

    class FakeOnyxAnalysis:
        def __init__(self):
            self.pipeline_name = None
            self.pipeline_version = None
            self.pipeline_url = None
            self.outputs = None

        def add_analysis_details(self, **kwargs):
            pass

        def add_methods(self, methods_dict):
            return False

        def add_versions_to_methods(self, onyx_versions):
            return False

        def add_results(self, top_result, results_dict):
            return False

        def add_server_records(self, **kwargs):
            pass

        def add_package_metadata(self, package_name):
            assert package_name == "fastq_read_stats"

        def check_analysis_object(self, publish_analysis=False):
            return (False, False)

        def write_analysis_to_json(self, result_file):
            result_file = Path(result_file)
            result_file.parent.mkdir(parents=True, exist_ok=True)
            payload = {"status": "ok"}
            with open(result_file, "w") as fh:
                json.dump(payload, fh)
            return str(result_file)

    monkeypatch.setattr(qc.oa, "OnyxAnalysis", FakeOnyxAnalysis)
    monkeypatch.setattr(
        qc.oa,
        "get_data_and_versions_from_onyx",
        lambda sample_id, server, fields: (None, {}, 0),
    )

    rc = qc.main()
    assert rc == 0
    assert output_dir.exists()
    assert (
        output_dir / "SAMPLE_OUTDIR.unclassified_readQC.analysis_fields.json"
    ).exists()


def test_get_unclassified_results_rounds_stats_to_three_decimal_places(tmp_path):
    qc_file = tmp_path / "readqc.tsv"

    pd.DataFrame(
        {
            "mean_phred_score": [30.123456, 31.234567],
            "read_length": [100.123456, 200.234567],
            "gc_content": [45.123456, 55.234567],
            "compression_ratio": [1.234567, 2.345678],
            "paired_base_complexity": [3.456789, 4.567891],
        }
    ).to_csv(qc_file, sep="\t", index=False)

    result, exitcode = qc.get_unclassified_results([qc_file], 0)
    stats = result["r1"]

    assert exitcode == 0
    assert stats["mean_phred_score"]["mean"] == 30.679
    assert stats["read_length"]["mean"] == 150.179
    assert stats["gc_content"]["mean"] == 50.179
    assert stats["compression_ratio"]["mean"] == 1.79
    assert stats["paired_base_complexity"]["mean"] == 4.012
    assert stats["unclassified_read_count"] == 2
    assert stats["unclassified_read_qc_table"] == qc_file


def test_main_end_to_end_single_end_writes_json(monkeypatch, tmp_path):
    output_dir = tmp_path / "output"
    output_dir.mkdir(parents=True, exist_ok=True)

    qc_file = tmp_path / "single_end.tsv"
    make_qc_tsv(qc_file, n_rows=2)

    args = {
        "climbid": "SAMPLE_SINGLE",
        "server": "devscape",
        "output": str(output_dir),
        "pipeline_info": "fastq-read-stats,1.0,https://example.com",
        "readQC_file": [str(qc_file)],
        "store_onyx": True,
        "test_onyx": False,
        "prod_onyx": False,
    }

    monkeypatch.setattr(qc, "get_args", lambda: type("Args", (), args)())
    monkeypatch.setattr(qc, "set_up_logger", lambda *a, **k: None)

    class FakeOnyxAnalysis:
        def __init__(self):
            self.pipeline_name = None
            self.pipeline_version = None
            self.pipeline_url = None
            self.outputs = None

        def add_analysis_details(self, **kwargs):
            pass

        def add_methods(self, methods_dict):
            return False

        def add_versions_to_methods(self, onyx_versions):
            return False

        def add_results(self, top_result, results_dict):
            return False

        def add_server_records(self, **kwargs):
            pass

        def add_package_metadata(self, package_name):
            assert package_name == "fastq_read_stats"

        def check_analysis_object(self, publish_analysis=False):
            return (False, False)

        def write_analysis_to_json(self, result_file):
            result_file = Path(result_file)
            result_file.parent.mkdir(parents=True, exist_ok=True)
            payload = {
                "sample_id": "SAMPLE_SINGLE",
                "status": "ok",
                "top_result": "Total unclassified read count: 2",
            }
            with open(result_file, "w") as fh:
                json.dump(payload, fh)
            return str(result_file)

    monkeypatch.setattr(qc.oa, "OnyxAnalysis", FakeOnyxAnalysis)
    monkeypatch.setattr(
        qc.oa,
        "get_data_and_versions_from_onyx",
        lambda sample_id, server, fields: (None, {}, 0),
    )

    exit_code = qc.main()

    assert exit_code == 0

    out_json = output_dir / "SAMPLE_SINGLE.unclassified_readQC.analysis_fields.json"
    assert out_json.exists()

    with open(out_json, "r") as fh:
        payload = json.load(fh)

    assert payload["sample_id"] == "SAMPLE_SINGLE"
    assert payload["status"] == "ok"


def test_main_end_to_end_paired_end_writes_json(monkeypatch, tmp_path):
    output_dir = tmp_path / "output"
    output_dir.mkdir(parents=True, exist_ok=True)

    r1 = tmp_path / "r1.tsv"
    r2 = tmp_path / "r2.tsv"
    make_qc_tsv(r1, n_rows=2)
    make_qc_tsv(r2, n_rows=3)

    args = {
        "climbid": "SAMPLE_PAIRED",
        "server": "devscape",
        "output": str(output_dir),
        "pipeline_info": "fastq-read-stats,1.0,https://example.com",
        "readQC_file": [str(r1), str(r2)],
        "store_onyx": True,
        "test_onyx": False,
        "prod_onyx": False,
    }

    monkeypatch.setattr(qc, "get_args", lambda: type("Args", (), args)())
    monkeypatch.setattr(qc, "set_up_logger", lambda *a, **k: None)

    class FakeOnyxAnalysis:
        def __init__(self):
            self.pipeline_name = None
            self.pipeline_version = None
            self.pipeline_url = None
            self.outputs = None

        def add_analysis_details(self, **kwargs):
            pass

        def add_methods(self, methods_dict):
            return False

        def add_versions_to_methods(self, onyx_versions):
            return False

        def add_results(self, top_result, results_dict):
            return False

        def add_server_records(self, **kwargs):
            pass

        def add_package_metadata(self, package_name):
            assert package_name == "fastq_read_stats"

        def check_analysis_object(self, publish_analysis=False):
            return (False, False)

        def write_analysis_to_json(self, result_file):
            result_file = Path(result_file)
            result_file.parent.mkdir(parents=True, exist_ok=True)
            payload = {
                "sample_id": "SAMPLE_PAIRED",
                "status": "ok",
                "paired_end": True,
            }
            with open(result_file, "w") as fh:
                json.dump(payload, fh)
            return str(result_file)

    monkeypatch.setattr(qc.oa, "OnyxAnalysis", FakeOnyxAnalysis)
    monkeypatch.setattr(
        qc.oa,
        "get_data_and_versions_from_onyx",
        lambda sample_id, server, fields: (None, {}, 0),
    )

    exit_code = qc.main()

    assert exit_code == 0

    out_json = output_dir / "SAMPLE_PAIRED.unclassified_readQC.analysis_fields.json"
    assert out_json.exists()

    with open(out_json, "r") as fh:
        payload = json.load(fh)

    assert payload["sample_id"] == "SAMPLE_PAIRED"
    assert payload["paired_end"] is True
