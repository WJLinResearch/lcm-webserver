# Deployment configuration

`service.yaml.in` is JSON-formatted YAML 1.2 derived from the observed Cloud Run configuration of revision `lcm-analysis-00011-pr7`. It uses the GCS object API for both the verified private catalog and durable jobs; no GCS FUSE volume or filesystem lock is used. Fill the service account, private bucket, pinned object generation and AMD64 image digest placeholders only for an authorized project.

Preserved starting settings: 1 vCPU, 2 GiB, automatic scaling with minimum zero and maximum one instance, concurrency one, request-based CPU billing, timeout 600 seconds, a startup HTTP probe at `/api/health` (5-second period, 48 failures, 3-second probe timeout), private results TTL 86400 seconds, renewable lease 660 seconds and heartbeat 60 seconds. These are the observed operational settings, not universal capacity guarantees. Bucket IAM and public invocation IAM are separate from the template; it neither creates resources nor changes permissions.

The numeric catalog and user uploads are excluded from images and public source archives. The scientific catalog hash and pinned generation must match; missing or wrong data stop analysis. Keep catalog read permission separate from job read/write/delete permission.

The immutable Zenodo `1.0.0rc3-web2` source archive preserves the exact deployed runtime code but contains an earlier historical deployment template (180 seconds / FUSE). That template is superseded by this corrected file on GitHub and the final private delivery's current-service export; do not use the archived template as production configuration. No runtime or scientific calculation changed for this documentation correction.

For the existing authorized service, an image-only update preserves current runtime settings. Use the final private delivery's deployment scripts and before/after receipts for the project-specific command and rollback. A budget notification is not a hard spending cap. Production forced-worker-kill and a full 24-hour soak have not been performed.
