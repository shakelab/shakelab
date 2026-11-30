Purpose

Structure

How to run

How to configure SHAKESCENARIO_HOME

Development notes

## Scenario deletion

The WebUI submits deletion requests to the ShakeScenario TCP service
through its Python client. It never removes run directories directly.
Only registered, terminal jobs are eligible for deletion. The request
includes purge of the run directory; a missing directory does not
prevent deletion of a terminal database record. Historical runs without
a database record remain available for inspection but cannot be deleted
through the WebUI. If the server cannot confirm deletion, refresh the
archive before retrying.

## Job status and archive

The job registry accessed via TCP is authoritative for registered jobs.
The archive is the union of registered jobs and canonical local run
directories, including historical filesystem-only runs and jobs with
missing directories. If TCP lookup fails, only the filesystem archive
is available; an absent manifest is not evidence of completion.

Run summaries expose `status_source` (server, manifest, error_log,
unknown), `registered` (true, false, null if not verified) and
`has_run_directory`. The archive response also exposes
`registry_available`. Archived status is not a live job status.
Only verified registered terminal jobs have enabled delete controls.
The server must use the same run root as the WebUI. Registry listing
uses the existing paginated TCP operation, not a transactional snapshot;
concurrent registry changes can affect a listing until the next refresh.
