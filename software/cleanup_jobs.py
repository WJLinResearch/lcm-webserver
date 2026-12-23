"""Private administrative expiry sweep. Not routed through an anonymous API."""
from job_store import configured_store
from job_service import JobService
if __name__=='__main__':
 service=JobService(configured_store(),{})
 print({'expired_or_purged':service.cleanup(limit=1000)})
