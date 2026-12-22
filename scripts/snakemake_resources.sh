#!/usr/bin/env bash
# Resource flags matching config/config.yaml memory.slots + memory.total_mem_mb
# mem_mb must stay <= WSL usable RAM (.wslconfig memory=52GB -> ~50GB usable).
echo "--resources heavy_slot=1 star_slot=1 host_slot=1 gatk_slot=1 genmap_slot=1 mem_mb=50000"
