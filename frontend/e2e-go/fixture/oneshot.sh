# Extract and measure the output of the browser count fixture.
set -eu
request=''
IFS= read -r request || test -n "$request"
case "$request" in
    *'"verb":"extract"'*)
        verb=extract
        result='{"artifacts":[{"output_type":"counts","relative_path":"results/counts.tsv","mime_type":"text/tab-separated-values"}]}'
        ;;
    *'"verb":"qc"'*)
        verb=qc
        { read -r column && read -r total; } < sources/counts.tsv
        test "$column" = fragments
        case "$total" in ''|*[!0-9]*) exit 2 ;; esac
        result='{"metrics":[{"name":"fragments","display_name":"Fragments","value":"'"$total"'","unit":"count","scope":"run","source_artifact_id":"counts"}]}'
        ;;
    *) exit 2 ;;
esac
printf '{"schema_version":"helixweave-hook-v1","verb":"%s","ok":true,"issues":[],"result":%s}\n' "$verb" "$result"
