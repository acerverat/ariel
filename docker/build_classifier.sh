#!/bin/bash
set -euo pipefail

cd "$(dirname "${BASH_SOURCE[0]}")"
docker build -f Classifier_Dockerfile -t acerverat/ariel-classifier:1.0 .
