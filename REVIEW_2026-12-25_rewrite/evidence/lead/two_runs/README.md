# Two runs with one name (RUNL-4), and a panic in a queue (RUNL-6)

`run.sh` starts the same command twice with the file corrected in between, then a queue whose first file panics. `result.txt` is what came out: both processes say "completed"
and end with code 0, one result is lost; the panic ends the whole queue with code 101, and `roemer check` had accepted the file.
