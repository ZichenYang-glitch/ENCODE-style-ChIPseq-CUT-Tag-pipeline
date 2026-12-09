"""Bundled deployment factories and server-owned executable admission."""

from encode_pipeline.platform.discovery import BundledFactory
from encode_pipeline.adapters.encode import (
    EncodeStyleWorkflowAdapter,
    configure_encode_execution,
)
from encode_pipeline.adapters.bulk_rnaseq.deployment import (
    disable_local_execution,
    local_execution_configuration,
    load_default_bulk_rnaseq_adapter,
)
from encode_pipeline.adapters.hitrac_preprocess.deployment import (
    load_default_hitrac_adapter,
    local_execution_executable,
)


encode_factory = BundledFactory(
    lambda environ: EncodeStyleWorkflowAdapter(), trusted_commands=True
)
bulk_factory = BundledFactory(load_default_bulk_rnaseq_adapter)
hitrac_factory = BundledFactory(load_default_hitrac_adapter)


class BundledWorkerPolicy:
    configure_command_builder = staticmethod(configure_encode_execution)

    @staticmethod
    def allowed_executables(registry, settings, cleaner):
        configurations = []
        hitrac_executables = []
        allowed_executables = []
        for metadata in registry.list_metadata():
            adapter = registry.get(metadata.workflow_id)
            if isinstance(
                adapter, EncodeStyleWorkflowAdapter
            ) and registry.trusts_command_adapter(adapter):
                allowed_executables.append(
                    str(settings.encode_runner_root / "bin" / "snakemake")
                    if settings.encode_runner_root is not None
                    else "snakemake"
                )
            executable = local_execution_executable(adapter)
            if executable is not None:
                hitrac_executables.append(executable)
            configuration = local_execution_configuration(adapter)
            if configuration is None:
                continue
            if (
                settings.managed_docker_executable != configuration.docker_executable
                or settings.managed_docker_socket != configuration.docker_socket
            ):
                raise ValueError("managed Docker settings do not match adapter binding")
            configurations.append((adapter, configuration))

        if configurations and cleaner is None:
            for adapter, _configuration in configurations:
                disable_local_execution(adapter)
            configurations = []
        allowed_executables.extend(
            str(configuration.executable) for _, configuration in configurations
        )
        allowed_executables.extend(hitrac_executables)
        allowed_executables.extend(str(path) for path in settings.allowed_executables)
        return allowed_executables
