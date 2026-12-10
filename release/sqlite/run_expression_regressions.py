"""Original atlas/candidate regressions, plus the new expression behavior tests."""
import importlib.util
import os
from pathlib import Path
import secrets
import sys
import unittest

ROOT=Path(os.environ["AGENCRNA_ROOT"]).resolve()
sys.dont_write_bytecode=True
sys.path.insert(0,str(ROOT/'releases/agencrna-sqlite-v1.1.0/app'))
os.environ['DJANGO_SETTINGS_MODULE']='config.settings'
os.environ['AGENCRNA_SECRET_KEY']=secrets.token_urlsafe(48)
import django
django.setup()
from django.conf import settings
settings.ALLOWED_HOSTS=['testserver','127.0.0.1','localhost']
settings.DATABASES['default']['TEST']={'NAME':':memory:'}
for name in ['tests_atlas','tests_candidates']:
    spec=importlib.util.spec_from_file_location('app02.'+name,ROOT/'ncRNAdatabase/app02'/f'{name}.py')
    module=importlib.util.module_from_spec(spec)
    sys.modules[spec.name]=module
    spec.loader.exec_module(module)
    setattr(sys.modules['app02'],name,module)
    # The deliberate unavailable behavior is replaced by 10 expression tests.
    for value in vars(module).values():
        if isinstance(value,type) and issubclass(value,unittest.TestCase):
            legacy='test_expression_unavailable_is_distinct_from_zero_or_unknown_gene'
            if legacy in value.__dict__: delattr(value,legacy)
from django.test.runner import DiscoverRunner
failures=DiscoverRunner(verbosity=2,interactive=False).run_tests(['app02.tests_atlas','app02.tests_candidates'])
raise SystemExit(bool(failures))
