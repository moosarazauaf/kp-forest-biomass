"""Shared Earth Engine set-up for the KP forest biomass study."""
import os
import sys

FLOOD_MAP = r"C:/Users/Moosa/OneDrive/Desktop/Flood map"
BOX = [72.0, 34.2, 73.6, 35.9]  # Swat, Shangla, Buner, Dir and Kohistan forests


def init():
    sys.path.insert(0, FLOOD_MAP + "/backend")
    from dotenv import load_dotenv
    load_dotenv(FLOOD_MAP + "/backend/.env")
    load_dotenv(FLOOD_MAP + "/.env")
    cwd = os.getcwd()
    os.chdir(FLOOD_MAP + "/backend")  # the key path in .env is relative to the backend
    from gee_layers import init_ee
    init_ee()
    os.chdir(cwd)
    import ee
    return ee
