"""Unit tests for distributed computing support."""
from __future__ import annotations

import importlib.util
import sys
import textwrap
import types
from pathlib import Path
from unittest.mock import patch

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from dnadis.utils.distributed import (
    ClusterConfig,
    LocalExecutor,
    LocalFuture,
    ResourceSpec,
    _ExecutorlibWrapper,
    _patch_pysqa_template,
    _patch_sbatch_retry,
    _resource_spec_to_dict,
    clamp_resources,
    create_executor,
)
from dnadis.utils.resource_estimation import (
    estimate_fasta_bp,
    _file_size_bytes,
    _scale_time,
    estimate_blast_resources,
    estimate_cobiont_resources,
    estimate_debris_resources,
    estimate_depth_resources,
    estimate_pairwise_resources,
    estimate_synteny_resources,
)


# ===================================================================
# distributed.py tests
# ===================================================================
class TestResourceSpec:
    def test_defaults(self):
        spec = ResourceSpec()
        assert spec.cores == 1
        assert spec.memory_gb == 2.0
        assert spec.time_minutes == 60
        assert spec.job_name == ""
        assert spec.partition == ""
        assert spec.qos == ""

    def test_custom(self):
        spec = ResourceSpec(cores=16, memory_gb=64.0, time_minutes=360, job_name="test")
        assert spec.cores == 16
        assert spec.memory_gb == 64.0
        assert spec.time_minutes == 360
        assert spec.job_name == "test"


class TestClusterConfig:
    def test_defaults(self):
        cfg = ClusterConfig()
        assert cfg.enabled is False
        assert cfg.max_threads == 64
        assert cfg.max_mem_gb == 128.0
        assert cfg.max_time_minutes == 720
        assert cfg.partition == "cpuq"
        assert cfg.qos == ""


class TestClampResources:
    def test_caps_to_maximums(self):
        spec = ResourceSpec(cores=128, memory_gb=500.0, time_minutes=2000)
        cfg = ClusterConfig(max_threads=32, max_mem_gb=64.0, max_time_minutes=720)
        result = clamp_resources(spec, cfg)
        assert result.cores == 32
        assert result.memory_gb == 64.0
        assert result.time_minutes == 720

    def test_fills_default_partition_qos(self):
        spec = ResourceSpec(partition="", qos="")
        cfg = ClusterConfig(partition="gpuq", qos="highpri")
        result = clamp_resources(spec, cfg)
        assert result.partition == "gpuq"
        assert result.qos == "highpri"

    def test_preserves_explicit_partition_qos(self):
        spec = ResourceSpec(partition="custom", qos="custom")
        cfg = ClusterConfig(partition="gpuq", qos="highpri")
        result = clamp_resources(spec, cfg)
        assert result.partition == "custom"
        assert result.qos == "custom"

    def test_no_clamping_when_under_limits(self):
        spec = ResourceSpec(cores=4, memory_gb=8.0, time_minutes=30)
        cfg = ClusterConfig(max_threads=64, max_mem_gb=128.0, max_time_minutes=720)
        result = clamp_resources(spec, cfg)
        assert result.cores == 4
        assert result.memory_gb == 8.0
        assert result.time_minutes == 30


class TestLocalFuture:
    def test_success(self):
        f = LocalFuture(lambda x: x * 2, 21)
        assert f.done()
        assert f.result() == 42

    def test_exception(self):
        def bad():
            raise ValueError("boom")
        f = LocalFuture(bad)
        assert f.done()
        with pytest.raises(ValueError, match="boom"):
            f.result()

    def test_kwargs(self):
        def add(a, b=0):
            return a + b
        f = LocalFuture(add, 3, b=7)
        assert f.result() == 10


class TestLocalExecutor:
    def test_submit_and_result(self):
        with LocalExecutor() as ex:
            f = ex.submit(sum, [1, 2, 3])
            assert f.result() == 6

    def test_submit_ignores_resource_spec(self):
        spec = ResourceSpec(cores=99)
        with LocalExecutor() as ex:
            f = ex.submit(lambda: 42, resource_spec=spec)
            assert f.result() == 42

    def test_context_manager(self):
        ex = LocalExecutor()
        with ex as ctx:
            assert ctx is ex


class TestResourceSpecToDict:
    def test_conversion(self):
        spec = ResourceSpec(
            cores=8, memory_gb=16.5, time_minutes=30,
            partition="cpuq", qos="default",
        )
        d = _resource_spec_to_dict(spec)
        assert d["cores"] == 1  # always 1 → serial backend (no MPI)
        assert d["threads_per_core"] == 8  # pysqa: 1×8 → --cpus-per-task=8
        assert d["memory_max"] == 17  # ceil(16.5) → integer GB for SLURM
        assert d["run_time_max"] == 1800  # 30 * 60 seconds
        assert d["partition"] == "cpuq"
        assert d["qos"] == "default"

    def test_empty_partition_and_qos_omitted(self):
        spec = ResourceSpec(cores=4, partition="", qos="")
        d = _resource_spec_to_dict(spec)
        assert "partition" not in d
        assert "qos" not in d

    def test_memory_ceiled_to_integer(self):
        spec = ResourceSpec(memory_gb=7.281214928)
        d = _resource_spec_to_dict(spec)
        assert d["memory_max"] == 8  # ceil → integer GB for SLURM


@pytest.mark.skipif(
    not importlib.util.find_spec("pysqa"),
    reason="pysqa not installed",
)
class TestPatchPysqaTemplate:
    @pytest.mark.parametrize("cpu_line", [
        "#SBATCH --ntasks={{cores}}",          # pysqa >= 1.0
        "#SBATCH --cpus-per-task={{cores}}",   # older pysqa
    ])
    def test_single_node_cpus_per_task_and_qos(self, cpu_line):
        """Patching yields one task with --cpus-per-task on one node, plus --qos."""
        from jinja2 import Template
        from pysqa.wrapper import slurm as _slurm_mod

        original = _slurm_mod.template
        try:
            _slurm_mod.template = (
                "#!/bin/bash\n#SBATCH --partition={{partition}}\n"
                f"{cpu_line}\n\n{{{{command}}}}\n"
            )
            _patch_pysqa_template()
            out = Template(_slurm_mod.template).render(
                partition="cpuq", cores=16, qos="cpu_snice", command="run")
            assert "#SBATCH --nodes=1" in out
            assert "#SBATCH --ntasks=1\n" in out
            assert "#SBATCH --cpus-per-task=16" in out
            assert "--ntasks=16" not in out
            assert "#SBATCH --qos=cpu_snice" in out
            no_qos = Template(_slurm_mod.template).render(
                partition="cpuq", cores=4, qos=None, command="run")
            assert "--qos" not in no_qos
        finally:
            _slurm_mod.template = original

    def test_installed_template_is_patched(self):
        """The template shipped with the installed pysqa is recognised."""
        from pysqa.wrapper import slurm as _slurm_mod

        original = _slurm_mod.template
        try:
            _patch_pysqa_template()
            assert "#SBATCH --cpus-per-task={{cores}}" in _slurm_mod.template
            assert "#SBATCH --qos={{qos}}" in _slurm_mod.template
            assert "--ntasks={{cores}}" not in _slurm_mod.template
        finally:
            _slurm_mod.template = original

    def test_idempotent(self):
        """Calling _patch_pysqa_template twice doesn't duplicate the directive."""
        from pysqa.wrapper import slurm as _slurm_mod

        original = _slurm_mod.template
        try:
            _patch_pysqa_template()
            after_first = _slurm_mod.template
            _patch_pysqa_template()
            assert _slurm_mod.template == after_first
        finally:
            _slurm_mod.template = original


class _FakeExecutorlib:
    """Records how the wrapper shuts executorlib down."""

    def __init__(self):
        from concurrent.futures import Future
        self._Future = Future
        self.calls = []

    def submit(self, fn, *args, **kwargs):
        return self._Future()

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.calls.append("exit")

    def shutdown(self, wait=True, *, cancel_futures=False):
        self.calls.append(("shutdown", wait, cancel_futures))


class TestExecutorlibWrapperShutdown:
    def test_waits_when_every_job_was_collected(self, tmp_path):
        inner = _FakeExecutorlib()
        cache = tmp_path / "cache"
        cache.mkdir()
        with _ExecutorlibWrapper(inner, cache_dir=cache) as ex:
            fut = ex.submit(len, "abc")
            fut.set_result(3)
        assert inner.calls == ["exit"]
        assert not cache.exists()

    def test_cancels_jobs_nobody_waited_for(self):
        inner = _FakeExecutorlib()
        with _ExecutorlibWrapper(inner) as ex:
            ex.submit(len, "abc").set_result(3)
            ex.submit(len, "never collected")
        assert inner.calls == [("shutdown", False, True)]


class TestSubmitReferenceCompleasm:
    def _args(self, **kw):
        base = dict(compleasm_lineage="liliopsida", skip_compleasm=False, threads=4,
                    compleasm_library=None, compleasm_path=None,
                    reference_name=None, ref="ref.fa")
        base.update(kw)
        return types.SimpleNamespace(**base)

    def _submit(self, args, tmp_path, cluster):
        from dnadis.detection.compleasm import submit_reference_compleasm
        ex = LocalExecutor()
        with patch.object(ex, "submit") as submit:
            rc = submit_reference_compleasm(
                args, types.SimpleNamespace(ref=Path("ref.fa")), tmp_path, ex, cluster)
        return rc, submit

    def test_not_submitted_without_compleasm(self, tmp_path):
        for args in (self._args(compleasm_lineage=None), self._args(skip_compleasm=True)):
            rc, submit = self._submit(args, tmp_path, ClusterConfig())
            assert rc is None and not submit.called

    def test_local_runs_when_needed(self, tmp_path):
        """The local executor runs jobs on submission: wait for the first report."""
        rc, submit = self._submit(self._args(), tmp_path, ClusterConfig())
        assert rc is not None and not submit.called
        assert rc.reference_name == "ref"  # --reference-name, else the FASTA stem

    def test_cluster_submits_at_once(self, tmp_path):
        rc, submit = self._submit(self._args(reference_name="Ref v1"), tmp_path,
                                  ClusterConfig(enabled=True))
        assert submit.called and rc.reference_name == "Ref v1"
        assert submit.call_args.kwargs["output_dir"] == tmp_path / "reference" / "compleasm"


class TestCreateExecutor:
    def test_disabled_returns_local(self):
        cfg = ClusterConfig(enabled=False)
        ex = create_executor(cfg)
        assert isinstance(ex, LocalExecutor)

    def test_enabled_without_executorlib_raises(self):
        """When executorlib is not installed, exits with error."""
        cfg = ClusterConfig(enabled=True)
        with patch.dict("sys.modules", {"executorlib": None}):
            with pytest.raises(SystemExit):
                create_executor(cfg)

@pytest.mark.skipif(
    not importlib.util.find_spec("executorlib"),
    reason="executorlib not installed",
)
class TestSbatchRetry:
    """Tests for the subprocess.check_output retry wrapper.

    The retry patch replaces the ``subprocess`` module in the scheduler's
    namespace so that ``check_output`` retries on ``CalledProcessError``.
    This works even when pysqa stores a direct reference to
    ``pysqa_execute_command`` because the function still looks up
    ``subprocess`` from its own module globals on every call.
    """

    def test_retries_on_failure_then_succeeds(self):
        """Retry logic retries on CalledProcessError and returns on success."""
        import subprocess as _subprocess
        from dnadis.utils.distributed import _find_sbatch_caller_module
        _sched_mod = _find_sbatch_caller_module()

        # Clean slate: remove any prior patch
        _orig_subprocess = _sched_mod.subprocess
        if hasattr(_sched_mod, "_sbatch_retry_patched"):
            delattr(_sched_mod, "_sbatch_retry_patched")
        _sched_mod.subprocess = _subprocess

        call_count = 0
        _real_check_output = _subprocess.check_output

        def _flaky(*args, **kwargs):
            nonlocal call_count
            call_count += 1
            if call_count < 3:
                raise _subprocess.CalledProcessError(1, "sbatch")
            return b"12345\n"

        _subprocess.check_output = _flaky
        try:
            _patch_sbatch_retry(max_retries=5, base_delay=0.01)
            # The patched check_output retries _flaky via the module replacement
            result = _sched_mod.subprocess.check_output(["sbatch", "test.sh"])
            assert result == b"12345\n"
            assert call_count == 3
        finally:
            _subprocess.check_output = _real_check_output
            if hasattr(_sched_mod, "_sbatch_retry_patched"):
                delattr(_sched_mod, "_sbatch_retry_patched")
            _sched_mod.subprocess = _orig_subprocess

    def test_raises_after_max_retries(self):
        """Raises CalledProcessError after exhausting retries."""
        import subprocess as _subprocess
        from dnadis.utils.distributed import _find_sbatch_caller_module
        _sched_mod = _find_sbatch_caller_module()

        _orig_subprocess = _sched_mod.subprocess
        if hasattr(_sched_mod, "_sbatch_retry_patched"):
            delattr(_sched_mod, "_sbatch_retry_patched")
        _sched_mod.subprocess = _subprocess

        _real_check_output = _subprocess.check_output

        def _always_fail(*args, **kwargs):
            raise _subprocess.CalledProcessError(1, "sbatch")

        _subprocess.check_output = _always_fail
        try:
            _patch_sbatch_retry(max_retries=2, base_delay=0.01)
            with pytest.raises(_subprocess.CalledProcessError):
                _sched_mod.subprocess.check_output(["sbatch", "test.sh"])
        finally:
            _subprocess.check_output = _real_check_output
            if hasattr(_sched_mod, "_sbatch_retry_patched"):
                delattr(_sched_mod, "_sbatch_retry_patched")
            _sched_mod.subprocess = _orig_subprocess


# ===================================================================
# resource_estimation.py tests
# ===================================================================
class TestFileHelpers:
    def test_file_size_nonexistent(self):
        assert _file_size_bytes(Path("/nonexistent/path.fa")) == 0

    def test_file_size_real(self, tmp_path):
        p = tmp_path / "test.fa"
        p.write_text(">seq\nACGT\n")
        assert _file_size_bytes(p) == 10

    def test_estimate_bp_plain_fasta(self, tmp_path):
        p = tmp_path / "genome.fa"
        p.write_bytes(b"x" * 1000)  # 1KB
        bp = estimate_fasta_bp(p)
        assert bp == 980  # ~98% of a plain FASTA is sequence

    def test_estimate_bp_gzip(self, tmp_path):
        p = tmp_path / "genome.fa.gz"
        p.write_bytes(b"x" * 1000)
        bp = estimate_fasta_bp(p)
        assert bp == 4000  # ~4 bp per gzipped byte

    def test_estimate_bp_nonexistent(self):
        assert estimate_fasta_bp(Path("/no/file")) == 0


class TestScaleTime:
    def test_base_case(self):
        # genome == scale_bp → factor == 1 → returns base × safety
        from dnadis.utils.resource_estimation import _TIME_SAFETY_FACTOR as SF
        assert _scale_time(60, 500_000_000) == 60 * SF

    def test_scales_up(self):
        # 2x genome → at least 2x base × safety
        from dnadis.utils.resource_estimation import _TIME_SAFETY_FACTOR as SF
        assert _scale_time(60, 1_000_000_000) == 120 * SF

    def test_minimum(self):
        # Small genome → still returns base_minutes × safety
        from dnadis.utils.resource_estimation import _TIME_SAFETY_FACTOR as SF
        assert _scale_time(60, 1000) == 60 * SF

    def test_zero_bp(self):
        from dnadis.utils.resource_estimation import _TIME_SAFETY_FACTOR as SF
        assert _scale_time(60, 0) == 60 * SF


class TestEstimateSyntenyResources:
    def test_protein_mode(self, tmp_path):
        ref = tmp_path / "ref.fa"
        qry = tmp_path / "qry.fa"
        ref.write_bytes(b"x" * 100_000)
        qry.write_bytes(b"x" * 200_000)
        cfg = ClusterConfig(max_threads=32)
        spec = estimate_synteny_resources(ref, qry, "protein", cfg)
        assert spec.cores <= 32
        assert spec.memory_gb >= 1.0
        assert spec.time_minutes >= 30
        assert spec.job_name == "synteny"

    def test_nucleotide_mode(self, tmp_path):
        ref = tmp_path / "ref.fa"
        qry = tmp_path / "qry.fa"
        ref.write_bytes(b"x" * 100_000)
        qry.write_bytes(b"x" * 100_000)
        cfg = ClusterConfig(max_threads=16)
        spec = estimate_synteny_resources(ref, qry, "nucleotide", cfg)
        assert spec.cores <= 16
        assert spec.memory_gb >= 4.0
        assert spec.job_name == "synteny"

    def test_clamped_to_config(self, tmp_path):
        ref = tmp_path / "ref.fa"
        qry = tmp_path / "qry.fa"
        ref.write_bytes(b"x" * 100)
        qry.write_bytes(b"x" * 100)
        cfg = ClusterConfig(max_threads=4, max_mem_gb=3.0, max_time_minutes=10)
        spec = estimate_synteny_resources(ref, qry, "protein", cfg)
        assert spec.cores <= 4
        assert spec.memory_gb <= 3.0
        assert spec.time_minutes <= 10


class TestEstimateBlastResources:
    def test_basic(self, tmp_path):
        qry = tmp_path / "qry.fa"
        qry.write_bytes(b"x" * 50_000)
        cfg = ClusterConfig()
        spec = estimate_blast_resources(qry, cfg, job_name="organelle")
        assert spec.cores <= 8
        assert spec.memory_gb == 2.0
        assert spec.job_name == "organelle"


class TestEstimateDebrisResources:
    def test_basic(self, tmp_path):
        qry = tmp_path / "qry.fa"
        qry.write_bytes(b"x" * 50_000)
        cfg = ClusterConfig()
        spec = estimate_debris_resources(qry, cfg)
        assert spec.job_name == "debris"
        assert spec.memory_gb >= 1.0


class TestEstimateReferenceHomologyResources:
    def test_sized_by_reference_and_query(self, tmp_path):
        from dnadis.utils.resource_estimation import estimate_reference_homology_resources

        ref = tmp_path / "ref.fa"
        ref.write_bytes(b"x" * 2_000_000)
        cfg = ClusterConfig()
        small = estimate_reference_homology_resources(ref, 1_000_000, cfg)
        assert small.job_name == "ref_homology"
        assert small.memory_gb >= 4.0
        assert small.cores <= 16
        large = estimate_reference_homology_resources(ref, 2_000_000_000, cfg)
        assert large.time_minutes > small.time_minutes
        assert large.memory_gb >= small.memory_gb

    def test_time_grows_with_reference(self, tmp_path):
        from dnadis.utils.resource_estimation import estimate_reference_homology_resources

        small_ref = tmp_path / "small.fa"
        small_ref.write_bytes(b"x" * 2_000_000)
        large_ref = tmp_path / "large.fa"
        with large_ref.open("wb") as fh:
            fh.truncate(3_000_000_000)  # sparse
        cfg = ClusterConfig(max_time_minutes=10_000, max_mem_gb=1_000)
        query_bp = 100_000_000
        small = estimate_reference_homology_resources(small_ref, query_bp, cfg)
        large = estimate_reference_homology_resources(large_ref, query_bp, cfg)
        assert large.time_minutes > small.time_minutes


class TestEstimateCobiontResources:
    def test_with_index(self, tmp_path):
        idx_prefix = str(tmp_path / "cfr_idx")
        idx_file = tmp_path / "cfr_idx.1.cfr"
        idx_file.write_bytes(b"x" * 4_000_000_000)  # 4GB index
        cfg = ClusterConfig()
        spec = estimate_cobiont_resources(idx_prefix, cfg)
        assert spec.memory_gb > 4.0  # Should be index_size * 1.2 + 2
        assert spec.job_name == "cobiont"

    def test_without_index(self, tmp_path):
        idx_prefix = str(tmp_path / "missing_idx")
        cfg = ClusterConfig()
        spec = estimate_cobiont_resources(idx_prefix, cfg)
        assert spec.memory_gb >= 4.0  # Minimum


class TestEstimatePairwiseResources:
    def test_basic(self, tmp_path):
        left = tmp_path / "left.fa"
        right = tmp_path / "right.fa"
        left.write_bytes(b"x" * 100_000)
        right.write_bytes(b"x" * 200_000)
        cfg = ClusterConfig(max_threads=32)
        spec = estimate_pairwise_resources(left, right, cfg)
        assert spec.cores <= 32
        assert spec.memory_gb >= 4.0
        assert spec.time_minutes >= 30
        assert spec.job_name == "pairwise"

    def test_clamped_to_config(self, tmp_path):
        left = tmp_path / "left.fa"
        right = tmp_path / "right.fa"
        left.write_bytes(b"x" * 100)
        right.write_bytes(b"x" * 100)
        cfg = ClusterConfig(max_threads=4, max_mem_gb=3.0, max_time_minutes=10)
        spec = estimate_pairwise_resources(left, right, cfg)
        assert spec.cores <= 4
        assert spec.memory_gb <= 3.0
        assert spec.time_minutes <= 10

    def test_memory_holds_whole_query_batch(self, tmp_path):
        from dnadis.utils.resource_estimation import minimap2_request_gb
        left = tmp_path / "left.fa.gz"
        right = tmp_path / "right.fa.gz"
        with left.open("wb") as fh:
            fh.truncate(800_000_000)  # ~3.2 Gb target
        with right.open("wb") as fh:
            fh.truncate(1_600_000_000)  # ~6.4 Gb query
        cfg = ClusterConfig(max_threads=32, max_mem_gb=1000.0)
        spec = estimate_pairwise_resources(left, right, cfg)
        expected = minimap2_request_gb(3_200_000_000, 6_400_000_000)
        assert spec.memory_gb == pytest.approx(expected)
        # Index of the target plus more than the query itself.
        assert spec.memory_gb > 3.2 * 8 + 6.4
        # The cap still applies; the job then runs with a smaller batch.
        capped = estimate_pairwise_resources(left, right, ClusterConfig(max_mem_gb=64.0))
        assert capped.memory_gb == 64.0
        # Protein mode (miniprot) holds no minimap2 batch.
        protein = estimate_pairwise_resources(left, right, cfg, protein=True)
        assert protein.memory_gb == pytest.approx(6.4 * 8 + 2.0)

    def test_nonexistent_files(self):
        cfg = ClusterConfig()
        spec = estimate_pairwise_resources(Path("/no/left.fa"), Path("/no/right.fa"), cfg)
        assert spec.memory_gb >= 4.0  # Minimum
        assert spec.job_name == "pairwise"


class TestEstimateDepthResources:
    def test_basic(self, tmp_path):
        reads = tmp_path / "reads.fq.gz"
        assembly = tmp_path / "asm.fa"
        reads.write_bytes(b"x" * 1_000_000)
        assembly.write_bytes(b"x" * 100_000)
        cfg = ClusterConfig()
        spec = estimate_depth_resources(reads, assembly, cfg)
        assert spec.cores <= 32
        assert spec.memory_gb >= 32.0
        assert spec.job_name == "depth"
