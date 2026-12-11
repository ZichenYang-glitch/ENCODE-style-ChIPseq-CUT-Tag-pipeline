# Count the fragments in the admitted TSV on stdin.
set -eu
read -r header
total=0
while read -r sample fragments; do
    total=$((total + fragments))
done
printf 'fragments\n%d\n' "$total"
