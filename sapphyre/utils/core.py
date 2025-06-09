from os import path

def iter_queue(queue):
    while not queue.empty():
        result = queue.get()
        yield result
        

def printv(msg, verbosity, reqverb=1) -> None:
    if verbosity >= reqverb:
        print(msg)
    # Future logging functionality can be added here

def get_temp_dir():
    if path.exists("/run/shm"):
        return "/run/shm"
    if path.exists("/dev/shm"):
        return "/dev/shm"
    return None

