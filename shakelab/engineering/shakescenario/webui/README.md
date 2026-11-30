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