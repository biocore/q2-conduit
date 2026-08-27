from q2_conduit import (
    ConduitIntensityTable, ConduitTaxonomyTable,
    ConduitIntensityDirectoryFormat, ConduitTaxonomyDirectoryFormat,
    PACKAGE_NAME)

from qiime2.plugin.testing import TestPluginBase


class TestTypes(TestPluginBase):
    package = f'{PACKAGE_NAME}.tests'

    def test_conduitintensitytable_semantic_types_registration(self):
        self.assertRegisteredSemanticType(ConduitIntensityTable)
        self.assertSemanticTypeRegisteredToFormat(
            ConduitIntensityTable,
            ConduitIntensityDirectoryFormat)

    # same-pattern-ok: one registration test per type kept explicit
    def test_conduittaxonomytable_semantic_types_registration(self):
        self.assertRegisteredSemanticType(ConduitTaxonomyTable)
        self.assertSemanticTypeRegisteredToFormat(
            ConduitTaxonomyTable,
            ConduitTaxonomyDirectoryFormat)
