import importlib
import typing
from dataclasses import dataclass, field

from bigraph_schema.schema import Node, String
from bigraph_schema.methods import infer, set_default, realize, render, wrap_default

from viva_ecoli_core.trust import TRUST_DOCUMENT_FILES_ENV, UntrustedFileError, trusted


@dataclass(kw_only=True)
class Method(Node):
    module: String = field(default_factory=String)
    instance: object = field(default_factory=object)
    attribute: String = field(default_factory=String)

    def _serialize_state(self, state):
        if isinstance(state, dict):
            return state
        return {
            'module': str(self.module),
            'instance': str(self.instance),
            'attribute': self.attribute,
        }


@infer.dispatch
def infer(core, value: typing.Callable, path: tuple=()):
    if hasattr(value, '__self__'):
        data = {
            'module': value.__module__,
            'instance': value.__self__.__class__.__name__,
            'attribute': value.__func__.__name__}
    else:
        data = {
            'module': value.__module__,
            'instance': None,
            'attribute': value.__name__}

    method = Method(**data)

    return set_default(method, value), []


@realize.dispatch
def realize(core, schema: Method, encode, path=()):
    if callable(encode):
        return schema, encode, []
    elif isinstance(encode, dict):
        module_name = encode.get('module') or str(schema.module)
        instance_name = encode.get('instance') or str(schema.instance)
        attribute_name = encode.get('attribute') or str(schema.attribute)

        # A serialized method names a module to import, and importing a module runs its code: imported only with the
        # owner's opt-in (viva_ecoli_core/trust.py), since a document can carry one. Callables built in the process (above)
        # are never imported.
        if not trusted():
            raise UntrustedFileError(
                f"viva_ecoli_core will not import {module_name!r} for a `method` value: importing a module runs its code, "
                f"and a document, which anyone can write, can name it. If you trust the document, set "
                f"{TRUST_DOCUMENT_FILES_ENV}=1 in the environment of the process that runs it.")
        mod = importlib.import_module(module_name)

        if instance_name and instance_name != 'None':
            cls = getattr(mod, instance_name)
            func = getattr(cls, attribute_name)
        else:
            func = getattr(mod, attribute_name)

        return schema, func, []
    else:
        return schema, encode, []

@render.dispatch
def render(schema: Method, defaults=False):
    data = {
        '_type': 'method',
        'module': schema.module,
        'instance': str(schema.instance),
        'attribute': schema.attribute}

    return wrap_default(schema, data) if defaults else data
