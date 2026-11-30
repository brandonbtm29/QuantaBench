"""The app's log folder and its job log file (2026-11-30): every line of a job's log also goes to jobs.log."""

import os
import re

from quantabench import app_log


def test_the_log_folder_is_the_environments_in_tests(tmp_path):
    assert app_log.log_dir() == tmp_path / "logs"                 # conftest's isolated_settings sets it
    assert app_log.job_log_path() == tmp_path / "logs" / app_log.JOB_LOG


def test_job_lines_go_to_the_file_with_the_time_and_the_job(tmp_path):
    assert app_log.job_line("#3 Build 2 molecules", "start")
    assert app_log.job_line("#3 Build 2 molecules", "two\nlines")
    text = app_log.job_log_path().read_text(encoding="utf-8").splitlines()
    assert len(text) == 3 and all(re.match(r"\d{4}-\d{2}-\d{2} \d{2}:\d{2}:\d{2} #3 Build 2 molecules: ", t) for t in text)
    assert [t.split(": ", 1)[1] for t in text] == ["start", "two", "lines"]
    assert app_log.problem() == ""


def test_the_file_rotates(tmp_path, monkeypatch):
    monkeypatch.setattr(app_log, "MAX_BYTES", 400)
    monkeypatch.setattr(app_log, "BACKUPS", 2)
    app_log.close()
    for i in range(60):
        app_log.job_line("#1 x", f"line {i:03d} " + "." * 40)
    app_log.close()
    names = sorted(p.name for p in (tmp_path / "logs").iterdir())
    assert names == ["jobs.log", "jobs.log.1", "jobs.log.2"]
    assert all(p.stat().st_size <= 400 for p in (tmp_path / "logs").iterdir())
    assert "line 059" in (tmp_path / "logs" / "jobs.log").read_text(encoding="utf-8")


def test_an_unwritable_log_folder_never_raises(tmp_path, monkeypatch):
    blocker = tmp_path / "not_a_folder"
    blocker.write_text("x", encoding="utf-8")
    monkeypatch.setenv(app_log.ENV, str(blocker / "logs"))
    assert app_log.job_line("#1 x", "lost") is False
    assert app_log.problem()
    monkeypatch.setenv(app_log.ENV, str(tmp_path / "ok"))
    assert app_log.job_line("#1 x", "kept") and app_log.problem() == ""
    assert os.path.isfile(tmp_path / "ok" / app_log.JOB_LOG)


def test_a_jobs_log_lines_reach_the_file(tmp_path):
    from quantabench.gui import job_queue

    job = job_queue.Job("Build 2 molecules", ["a", "b"], cfg=None)
    job.number = 7
    for i in range(job_queue.LOG_LINES + 5):
        job.log.append(f"step {i}")
    assert len(job.log) == job_queue.LOG_LINES and job.log[-1] == f"step {job_queue.LOG_LINES + 4}"
    lines = app_log.job_log_path().read_text(encoding="utf-8").splitlines()
    assert len(lines) == job_queue.LOG_LINES + 5                    # the file keeps what the dock drops
    assert lines[0].endswith("#7 Build 2 molecules: step 0")
    assert list(job_queue.JobLog(["x"], 5)) == ["x"]                 # a copy keeps working
