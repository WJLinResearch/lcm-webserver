FROM python:3.13-slim-bookworm@sha256:2250ab58be81eeb3fc8bf1aed26c0cf3f3067a82646d2d769e032613e7432d7f AS dependencies
COPY deployment/requirements-amd64-hashed.lock /tmp/requirements.lock
COPY deployment/wheelhouse /wheelhouse
RUN pip install --prefix=/install --no-index --find-links=/wheelhouse --require-hashes --no-compile -r /tmp/requirements.lock
FROM python:3.13-slim-bookworm@sha256:2250ab58be81eeb3fc8bf1aed26c0cf3f3067a82646d2d769e032613e7432d7f AS runtime
ENV PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1 MPLCONFIGDIR=/tmp/matplotlib PORT=8080 LCM_ATLAS=/data/catalog.json.gz PYTHONPATH=/app/software:/app/packages/python LCM_JOB_BACKEND=gcs LCM_JOB_TTL_SECONDS=86400 LCM_MAX_RETAINED_JOBS=1000 LCM_JOB_LEASE_SECONDS=660 LCM_JOB_HEARTBEAT_SECONDS=60
WORKDIR /app
COPY --from=dependencies /install /usr/local
COPY --chown=65532:65532 packages/python /app/packages/python
COPY --chown=65532:65532 software /app/software
USER 65532:65532
EXPOSE 8080
CMD ["sh","-c","exec gunicorn --chdir /app/software --bind 0.0.0.0:${PORT:-8080} --workers 1 --threads 4 --no-control-socket --timeout 660 --access-logfile - --access-logformat '%(h)s %(m)s %(U)s %(s)s %(L)s' --error-logfile - api:app"]
