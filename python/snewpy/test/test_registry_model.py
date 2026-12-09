"""Unit tests for the RegistryModel decorator.
"""
import unittest

from snewpy.models.registry_model import RegistryModel



class TestRegistryModel(unittest.TestCase):
    def test_no_args(self):
        """Test that the decorator works with no arguments."""
        @RegistryModel()
        class TestModel:
            def __init__(self):
                pass
        
        model = TestModel()
        self.assertEqual(model.__class__.__name__, "TestModel")
        self.assertEqual(model.metadata, {})

    def test_no_args_with_metadata(self):
        """Test that additional metadata can be added to the model."""
        @RegistryModel(opt=[True])
        class TestModel:
            def __init__(self):
                pass

        model = TestModel()
        self.assertEqual(model.metadata, {"opt": True})

    def test_registry_args(self):
        """Test that the decorator works with registry arguments."""
        @RegistryModel(
            arg=[0, 1],
            opt=[True],
        )
        class TestModel:
            def __init__(self, arg, opt=True, extra=None):
                self.extra = extra

        parameter_combinations = (
            {"arg": 0},  # required parameter only
            {"arg": 1, "opt": True},  # optional parameter
            {"arg": 0, "opt": True, "extra": 42},  # extra argument (not in registry)
        )
        for params in parameter_combinations:
            with self.subTest(params=params):
                model = TestModel(**params)
                # check that self.metadata contains exactly the registry parameters
                self.assertEqual(model.metadata, {"arg": params["arg"], "opt": True})
                # check that extra parameter is passed through to __init__
                self.assertEqual(model.extra, params.get("extra", None))

    def test_validation(self):
        """Test validation of parameter combinations."""
        @RegistryModel(
            arg1=[0, 1],
            arg2=[0, 1],

            _param_validator=lambda p: p["arg1"] == p["arg2"]
        )
        class TestModel:
            def __init__(self, arg1, arg2):
                pass

        self.assertEqual(
            TestModel.get_param_combinations(),
            [{"arg1": 0, "arg2": 0}, {"arg1": 1, "arg2": 1}]
        )

        for params in TestModel.get_param_combinations():
            with self.subTest(params=params):
                model = TestModel(**params)
                self.assertEqual(model.metadata, params)

        for params in (
            {"arg1": 0, "arg2": 1},  # individual parameters are valid, but combination is not
            {"arg1": 3, "arg2": 3},  # individual parameters are not valid, but combination is
        ):
            with self.assertRaises(ValueError):
                TestModel(**params)
