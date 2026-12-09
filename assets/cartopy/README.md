# Offline map coastlines

The `ne_110m_coastline` files are the Natural Earth 1:110 million coastline
dataset, public domain: https://www.naturalearthdata.com/about/terms-of-use/.

Source: https://naturalearth.s3.amazonaws.com/110m_physical/ne_110m_coastline.zip

Regenerate with `python scripts/setup_maps.py`. T2 reads these local files and
does not download plotting assets at runtime. Include the shapefile components
when sharing the code so map generation works offline.
