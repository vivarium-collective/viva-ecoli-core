"""The owner's opt-in for what a document names that would run code outside the model.

A service that runs documents its users upload (compose-api) runs them with the uploaded files beside them, so a
document must not choose a file EcoliWCM loads (an unpickle can run any code; v2ecoli/bridge.py) or a module a
serialized ``method`` value imports (importing runs its code; v2ecoli/types/method.py). v2ecoli does those only when
the person running the process has set ``V2ECOLI_TRUST_DOCUMENT_FILES=1`` in its environment. A document cannot set
it, and compose-api's runner never does.
"""

import os

#: Set to ``1`` by the person running the process to let v2ecoli use what a document names (module docstring).
TRUST_DOCUMENT_FILES_ENV = 'V2ECOLI_TRUST_DOCUMENT_FILES'


class UntrustedFileError(PermissionError):
    """v2ecoli was asked to load a file or import a module a document named without ``V2ECOLI_TRUST_DOCUMENT_FILES=1``
    in the environment."""


def trusted():
    """Whether the person running the process opted in (``V2ECOLI_TRUST_DOCUMENT_FILES=1``)."""
    return os.environ.get(TRUST_DOCUMENT_FILES_ENV) == '1'
