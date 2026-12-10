        // Use Django's static file path to reference the TSV file
        const tsvFilePath = "{% static 'tsv/35_29.tsv' %}";  // Path of the referenced TSV file

        // Use fetch to asynchronously read the TSV file from the server
        fetch(tsvFilePath)
            .then(response => {
                // Check the HTTP response status
                if (!response.ok) {
                    throw new Error(`HTTP error! status: ${response.status}`);
                }
                return response.text(); // Return the text content of the file
            })
            .then(tsvData => {
                // Split the TSV content into an array of lines
                const rows = tsvData.trim().split('\n');

                // Get the file header (first line)
                const headers = rows[0].split('\t');  // headers are column names, e.g. CellID, CellType, UMAP1, UMAP2

                // Initialize arrays to store the data
                const cellIds = [];   // stores cell IDs
                const cellTypes = []; // stores cell types
                const umap1 = [];     // stores UMAP 1 coordinates
                const umap2 = [];     // stores UMAP 2 coordinates

                // Iterate over data rows, starting from the second row (skip the header)
                for (let i = 1; i < rows.length; i++) {
                    const row = rows[i].split('\t'); // split each row by tab
                    cellIds.push(row[0]);            // add the cell ID to the cellIds array
                    cellTypes.push(row[1]);          // add the cell type to the cellTypes array
                    umap1.push(parseFloat(row[2]));  // convert the UMAP 1 coordinate to a float
                    umap2.push(parseFloat(row[3]));  // convert the UMAP 2 coordinate to a float
                }

                // Extract unique cell types, used to assign different colors
                const uniqueCellTypes = [...new Set(cellTypes)];

                // Assign a different color to each cell type
                const colorPalette = echarts.color.random();  // random color palette provided by ECharts
                const colorMapping = {};
                uniqueCellTypes.forEach((cellType, index) => {
                    // Assign a color to each unique cell type
                    colorMapping[cellType] = colorPalette[index % colorPalette.length];
                });

                // Prepare ECharts data: map cell types to colors and generate scatter plot data
                const seriesData = uniqueCellTypes.map(cellType => {
                    return {
                        name: cellType,
                        type: 'scatter',
                        symbolSize: 5,  // point size
                        itemStyle: {
                            color: colorMapping[cellType]  // color corresponding to the cell type
                        },
                        data: umap1.map((x, i) => {
                            // For each cell type, find the matching UMAP coordinates and return the point data
                            if (cellTypes[i] === cellType) {
                                return [x, umap2[i], cellIds[i]];  // return UMAP 1, UMAP 2 and the cell ID
                            }
                        }).filter(d => d)  // filter out undefined items
                    };
                });

                // Configure the ECharts chart options
                const option = {
                    title: {
                        text: 'Single-cell UMAP Scatter Plot'
                    },
                    tooltip: {
                        trigger: 'item',
                        formatter: function (params) {
                            // Tooltip on hover shows the cell ID and UMAP coordinates
                            return `Cell ID: ${params.data[2]}<br>UMAP1: ${params.data[0]}<br>UMAP2: ${params.data[1]}`;
                        }
                    },
                    legend: {
                        data: uniqueCellTypes,  // legend showing the different cell types
                        orient: 'vertical',
                        left: 'left'
                    },
                    xAxis: {
                        name: 'UMAP 1',  // x-axis name
                        type: 'value'
                    },
                    yAxis: {
                        name: 'UMAP 2',  // y-axis name
                        type: 'value'
                    },
                    series: seriesData  // scatter plot data
                };

                // Initialize and set up the ECharts chart
                const chartDom = document.getElementById('main');
                const myChart = echarts.init(chartDom);
                myChart.setOption(option);  // render the chart
            })
            .catch(error => {
                // Error handling
                console.error('Error loading TSV file:', error);
                alert('Failed to load the TSV file. Please check the file path.');
            });
