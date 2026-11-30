"""Tests of params.chromosomes in workflow/schemas/config_imputation.schema.yaml.

The imputation workflow checks its config against this schema when it starts,
so a value the schema rejects stops the run before any job is planned. Each
rejected value must fail on the rule it breaks, at the chromosomes key.
"""

import pytest
import yaml
from snakemake.exceptions import WorkflowError
from snakemake.utils import validate

from conftest import REPO

SCHEMA = str(REPO / "workflow" / "schemas" / "config_imputation.schema.yaml")
TEST_CONFIG = REPO / "config" / "test_imputation.yaml"
TEMPLATE = REPO / "config" / "template_imputation.yaml"


def load(path):
    with open(path) as handle:
        return yaml.safe_load(handle)


def config_with(chromosomes):
    config = load(TEST_CONFIG)
    config["params"]["chromosomes"] = chromosomes
    return config


# The test config leaves the key out, as a config written before it does, and
# the template lists 1 to 22.
@pytest.mark.parametrize("path", [TEST_CONFIG, TEMPLATE], ids=["test", "template"])
def test_shipped_configs_pass(path):
    validate(load(path), SCHEMA)


@pytest.mark.parametrize(
    "chromosomes", [[20, 21, 22], [22, 20], [1], list(range(1, 23))]
)
def test_accepted(chromosomes):
    validate(config_with(chromosomes), SCHEMA)


def test_float_with_integer_value_passes_the_schema():
    # JSON Schema counts 20.0 as an integer, which is why the workflow applies
    # int() to each value before it names files.
    validate(config_with([20.0]), SCHEMA)


@pytest.mark.parametrize(
    "chromosomes, rule",
    [
        ([], "minItems"),
        ([0], "minimum"),
        ([23], "maximum"),
        ([20, 21, 20], "uniqueItems"),
        (["20"], "type"),
        (["chr20"], "type"),
        ([20.5], "type"),
        ([True], "type"),
        (20, "type"),
        (None, "type"),
    ],
)
def test_rejected(chromosomes, rule):
    with pytest.raises(WorkflowError) as error:
        validate(config_with(chromosomes), SCHEMA)
    message = str(error.value)
    assert f"Failed validating '{rule}'" in message
    assert "['chromosomes']" in message
