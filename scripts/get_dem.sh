#!/usr/bin/env bash
# Download Copernicus GLO-30 tiles covering the Santa River upstream of La Balsa (AWS open data)
mkdir -p data/dem
for t in S09_00_W078_00 S10_00_W078_00 S11_00_W078_00; do
  n=Copernicus_DSM_COG_10_${t}_DEM
  curl -s -o data/dem/$n.tif https://copernicus-dem-30m.s3.amazonaws.com/$n/$n.tif
done
