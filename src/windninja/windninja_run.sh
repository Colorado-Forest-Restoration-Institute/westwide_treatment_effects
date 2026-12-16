#!/bin/bash

for day in {11..30}; do
  echo "=== Running WindNinja for day $day ==="
  WindNinja_cli az_case_study_windninja.cfg --start_day "$day" --stop_day "$day"
  echo "=== Finished day $day ==="
  echo
done

echo "All runs completed!"
