import psycopg2
import sys
import argparse

# Function to connect to the PostgreSQL database
def get_connection():
    return psycopg2.connect(
        dbname="daq",  # Change this to your database name
        user="phnxrc",  # Change this to your username
        host="sphnxdaqdbreplica.sdcc.bnl.gov",  # Change this if using a different host
        port="5432"  # Default port for PostgreSQL
    )

# Function to get runs within the specified time range from the database
def get_runs_within_time(calib_runs, all_runs, time):
    # Convert lists to string format for SQL query
    calib_runs_str = ', '.join(map(str, calib_runs))
    all_runs_str = ', '.join(map(str, all_runs))
    
    query = f"""
    WITH calib_runs AS (
        SELECT runnumber, brtimestamp AT TIME ZONE 'America/New_York' AT TIME ZONE 'utc' AS brtimestamp_utc
        FROM run
        WHERE runnumber IN ({calib_runs_str})
    ),
    runs_of_interest AS (
        SELECT runnumber, brtimestamp AT TIME ZONE 'America/New_York' AT TIME ZONE 'utc' AS brtimestamp_utc
        FROM run
        WHERE runnumber IN ({all_runs_str})
    )
    SELECT r.runnumber, r.brtimestamp_utc
    FROM runs_of_interest r
    JOIN calib_runs c
    ON ABS(EXTRACT(EPOCH FROM (r.brtimestamp_utc - c.brtimestamp_utc))) <= {time * 3600};  -- Convert hours to seconds
    """
    
    conn = get_connection()
    cursor = conn.cursor()
    cursor.execute(query)
    
    results = cursor.fetchall()
    
    cursor.close()
    conn.close()
    
    return results

# Main function to execute the script
def main():
    parser = argparse.ArgumentParser(description="Get runs within a specified time of each other.")
    parser.add_argument("-c", "--calib_runs", help="File with the list of calibrated runs", type=str, default="/sphenix/user/tmengel/AuAu-Dijets/new-jetsub/datav4/allcalib.list", required=False)
    parser.add_argument("-a", "--all_runs", help="File with the list of all runs", type=str, default="/sphenix/user/tmengel/AuAu-Dijets/new-jetsub/datav4/allruns.list", required=False)
    args = parser.parse_args()

    # Read run numbers from the files
    with open(args.calib_runs, "r") as f:
        calib_runs = [int(line.strip()) for line in f.readlines()]
    
    with open(args.all_runs, "r") as f:
        all_runs = [int(line.strip()) for line in f.readlines()]
    
    # Fetch runs for different time ranges and print the results
    for time in [1, 1.5, 2, 3, 12]:
        # Get runs within the specified time range
        runs_within_time = get_runs_within_time(calib_runs, all_runs, time)
        
        # Use a set to get unique run numbers
        unique_runs = set(run[0] for run in runs_within_time)
        
        # Print the count of unique runs for this time range
        print(f"{time} hour(s): {len(unique_runs)}")
    
    # Optionally output the total unique runs found across all time ranges
    print(f"Total unique runs found: {len(unique_runs)}")

if __name__ == "__main__":
    main()
