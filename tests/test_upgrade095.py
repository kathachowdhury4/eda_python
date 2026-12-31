"""U095 architecture and typed signature regression tests."""
from __future__ import annotations

import ast
import inspect
import json
from pathlib import Path
import tempfile
from types import MappingProxyType
from typing import get_type_hints
import unittest

from eda.quality_gate095 import audit, _signature_metrics
from eda.spec import Model, require, result
from eda.upgrade041 import registry as r41
from eda.upgrade045 import digital_reference, layout_reference
from eda.upgrade046 import reference as r46
from eda.upgrade047 import reference as r47
from eda.upgrade049 import reference as r49
from eda.upgrade051 import reference as r51
from eda.upgrade052 import reference as r52
from eda.web import create_app


class U095(unittest.TestCase):
    def test_static_gate_entire_package(self) -> None:
        previous = json.loads(Path("data/quality_baseline_u095.json").read_text())
        evidence = audit(Path("eda"), previous)
        self.assertTrue(evidence["passed"], evidence["gates"])
        self.assertEqual(evidence["signature_metrics"].get("missing_parameter", 0), 0)
        self.assertEqual(evidence["signature_metrics"].get("missing_return", 0), 0)
        self.assertEqual(evidence["metrics"].get("wildcard_import_review", 0), 0)
        self.assertEqual(evidence["metrics"].get("long_function_review", 0), 0)

    def test_gate_detects_unannotated_def(self) -> None:
        metrics, findings = _signature_metrics(ast.parse("def f(x, *args, **kw):\n    return x\n"))
        self.assertEqual(metrics["missing_parameter"], 3)
        self.assertEqual(metrics["missing_return"], 1)
        self.assertEqual(len(findings), 4)

    def test_reference_registry_is_immutable(self) -> None:
        for module in (r41, digital_reference, layout_reference, r46, r47, r49, r51, r52):
            registry = module._REFERENCE_STRATEGIES
            self.assertIsInstance(registry, MappingProxyType)
            self.assertTrue(registry)
            self.assertTrue(all(callable(v) for v in registry.values()))
            with self.assertRaises(TypeError):
                registry["new"] = lambda: True

    def test_application_service_substitution(self) -> None:
        from fastapi.testclient import TestClient
        from eda.service import Service
        class FakeService(Service):
            def __init__(self, path: Path) -> None:
                super().__init__(path)
                self.catalog.counts = lambda: {"injected": 1}
        with tempfile.TemporaryDirectory() as directory:
            fake = FakeService(Path(directory) / "injected.sqlite")
            app = create_app(configure_logs=False, service=fake)
            self.assertIs(app.state.service, fake)
            self.assertIn("/api/summary", app.openapi()["paths"])
            with TestClient(app) as client:
                response = client.get("/api/summary")
                self.assertEqual(response.status_code, 200)
                self.assertEqual(response.json(), {"injected": 1})

    def test_domain_hints_resolve(self) -> None:
        for fn in (Model.parameters, Model.run, result, require, create_app):
            hints = get_type_hints(fn)
            self.assertIn("return", hints)
            self.assertTrue(all(a.annotation is not inspect.Parameter.empty for a in inspect.signature(fn).parameters.values()))

    def test_frozen_numerical_phase_records(self) -> None:
        from dataclasses import is_dataclass
        from eda.nonlinear_structural_project import _SolidGeometry, _SolidLoadControl
        from eda.reuse_bio.cfd_builtin.fvm import _ScalarMeshGeometry, _ScalarIteration
        from eda.reuse_cfd.flow3d.solver import _SideGeometryState, _SideSparseTerms
        from eda.upgrade093.distributed import _DistributedIteration, _PartitionOutput
        for cls in (_SolidGeometry, _SolidLoadControl, _ScalarMeshGeometry, _ScalarIteration,
                    _SideGeometryState, _SideSparseTerms, _DistributedIteration, _PartitionOutput):
            self.assertTrue(is_dataclass(cls))
            self.assertTrue(cls.__dataclass_params__.frozen)


if __name__ == "__main__":
    unittest.main()
