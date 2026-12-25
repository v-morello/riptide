from pathlib import Path

import yaml

from riptide.pipeline.config_models import PipelineConfig


def test_example_pipeline_config_is_valid():
    """Validate the example pipeline configuration."""
    config_path = (
        Path(__file__).parents[1]
        / "src"
        / "riptide"
        / "pipeline"
        / "config"
        / "example.yaml"
    )
    with config_path.open() as config_file:
        config_data = yaml.safe_load(config_file)

    assert isinstance(PipelineConfig.model_validate(config_data), PipelineConfig)
