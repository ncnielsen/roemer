#!/bin/bash
[ "$1" = --list ] && { echo "kernel_matches_processor: test"; exit 0; }
if grep -q good ../kernel.txt; then echo "test result: ok. 1 passed; 0 failed"; else echo "test result: FAILED. 0 passed; 1 failed"; exit 101; fi
