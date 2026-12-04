#!/bin/bash

for f in *.out; do
  # Skip if no matching files
  [ -e "$f" ] || continue

  lastline=$(tail -n 1 "$f")
  if [[ "$lastline" != "ROOT macro executed successfully." ]]; then
    echo "$f"
	cat $f | grep keys
	cat ${f/.out/.err} | grep keys
	  
fi
done

