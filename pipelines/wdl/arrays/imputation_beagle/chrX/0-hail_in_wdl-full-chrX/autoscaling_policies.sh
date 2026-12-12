#!/usr/bin/env bash
# Create the two Dataproc autoscaling policies the full-chrX config names.
# Run once, in the project and region the workflow runs in.
set -euo pipefail
PROJECT=terra-07e91eb0
REGION=us-central1

for MAX in 30 50; do
  cat > hail-autoscale-w2-s$MAX.yaml <<YAML
workerConfig:
  minInstances: 2
  maxInstances: 2
secondaryWorkerConfig:
  minInstances: 0
  maxInstances: $MAX
basicAlgorithm:
  cooldownPeriod: 120s
  yarnConfig:
    scaleUpFactor: 1.0
    scaleDownFactor: 0.5
    gracefulDecommissionTimeout: 1200s
YAML
  gcloud dataproc autoscaling-policies import hail-autoscale-w2-s$MAX \
      --source hail-autoscale-w2-s$MAX.yaml --project $PROJECT --region $REGION --quiet
done
gcloud dataproc autoscaling-policies list --project $PROJECT --region $REGION
