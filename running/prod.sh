./tb.sh init tasks
./tb.sh workflow workflow.py
SQUIP_NTOMP=12 nohup ./tb.sh run tree > tb_run.log 2>&1 &
python collect_results.py --csv summary.csv

