import gc


def pytest_runtest_setup(item):
    """Free the Tk windows of earlier tests here, in the main thread: when Python happens
    to do it in a worker thread of a later test, Tk blocks or ends the process."""
    gc.collect()
