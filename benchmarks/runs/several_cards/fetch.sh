#!/bin/bash
# On another computer, while run.sh works on the rented one: fetches its small results every five minutes until it has ended.
#   fetch.sh "ssh -p PORT root@ADDRESS" FOLDER_THERE FOLDER_HERE
set -u
[ $# = 3 ] || { sed -n '2,3p' "$0"; exit 2; }
mkdir -p "$3"
while :; do
    ended=; $1 "test -e $2/ended" 2>/dev/null && ended=yes      # (asked before fetching: what is fetched then is the last)
    if $1 "cat $2/small.tar.gz" > "$3/small.new" 2>/dev/null && tar -tzf "$3/small.new" > /dev/null 2>&1; then
        mv "$3/small.new" "$3/small.tar.gz"; tar -xzf "$3/small.tar.gz" -C "$3"; echo "$(date '+%H:%M')  $(tail -1 "$3/status")"
    else echo "$(date '+%H:%M')  nothing fetched"; fi
    [ -n "$ended" ] && { echo "it has ended"; exit 0; }
    sleep 300
done
