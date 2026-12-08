#!/bin/bash
set -e

cmake -S code -B code/build
cmake --build code/build
