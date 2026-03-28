#!/bin/bash

echo "Iniciando..."

for arquivo in input/*.txt; do
    python3 process_data.py "$arquivo" &
done

wait

echo "Todos os arquivos foram processados!"