"""The owner's opt-in for what a document names that would run code outside the model.

A service that runs documents its users upload (compose-api) runs them with the uploaded files beside them, so a
document must not choose a file EcoliWCM loads (an unpickle can run any code; viva_ecoli_core/bridge.py) or a module a
serialized ``method`` value imports (importing runs its code; viva_ecoli_core/types/method.py). viva_ecoli_core does those only when
the person running the process has set ``VIVA_ECOLI_CORE_TRUST_DOCUMENT_FILES=1`` in its environment. A document cannot set
it, and compose-api's runner never does.
"""

import os

#: Set to ``1`` by the person running the process to let viva_ecoli_core use what a document names (module docstring).
TRUST_DOCUMENT_FILES_ENV = 'VIVA_ECOLI_CORE_TRUST_DOCUMENT_FILES'


class UntrustedFileError(PermissionError):
    """viva_ecoli_core was asked to load a file or import a module a document named without ``VIVA_ECOLI_CORE_TRUST_DOCUMENT_FILES=1``
    in the environment."""


def trusted():
    """Whether the person running the process opted in (``VIVA_ECOLI_CORE_TRUST_DOCUMENT_FILES=1``)."""
    return os.environ.get(TRUST_DOCUMENT_FILES_ENV) == '1'
