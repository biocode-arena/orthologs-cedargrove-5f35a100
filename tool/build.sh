#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
exec g++ -O3 -DNDEBUG -std=c++17 -fopenmp -pthread -Wall -Wextra main.cpp -o cedar
