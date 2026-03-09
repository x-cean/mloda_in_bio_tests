import logging
from typing import Any, Set
from mloda.core.abstract_plugins.function_extender import Extender, ExtenderHook

# Set up basic logging to write to a file
logging.basicConfig(
    filename='mloda_audit_trace.log',
    level=logging.INFO,
    format='%(asctime)s - %(name)s - %(levelname)s - %(message)s'
)
logger = logging.getLogger("MLODA_Audit")

class ComplianceAuditExtender(Extender):
    """
    An mloda Extender that automatically intercepts every feature calculation
    across the entire DAG to log execution times, data access, and lineage.
    """
    
    def wraps(self) -> Set[ExtenderHook]:
        # We want to hook in around feature calculations
        return {ExtenderHook.FEATURE_GROUP_CALCULATE_FEATURE}

    def __call__(self, func: Any, *args: Any, **kwargs: Any) -> Any:
        
        # We can extract the feature group class and the features if possible
        # from kwargs/args, but since we are wrapping the dynamic call, 
        # we will at least log the function executing.
        
        logger.info(
            f"[START RUN] Executing {func.__name__} in {func.__module__}"
        )
        
        # Yield control back to MLODA to actually run the plugin computations 
        result = func(*args, **kwargs)
        
        # POST-CALCULATION LOGGING
        logger.info(
            f"[SUCCESS] Execution of {func.__name__} completed returning {type(result)}."
        )

        return result
