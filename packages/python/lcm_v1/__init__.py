__version__='1.1.1+sourcefix1'
from .core import LCM

from .client import LCMClient

def prepare_input(text,options=None):
    """Shared canonical/measurement preparation without catalog, QC or ranking."""
    return LCM.parse(None,text,options or {})

__package_version__='1.1.2'
