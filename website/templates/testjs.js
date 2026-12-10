        // 使用Django的静态文件路径引用TSV文件
        const tsvFilePath = "{% static 'tsv/35_29.tsv' %}";  // 引用TSV文件路径

        // 使用fetch函数来从服务器端异步读取TSV文件
        fetch(tsvFilePath)
            .then(response => {
                // 检查HTTP响应状态
                if (!response.ok) {
                    throw new Error(`HTTP error! status: ${response.status}`);
                }
                return response.text(); // 返回文件的文本内容
            })
            .then(tsvData => {
                // 将TSV文件的内容按行分割成一个数组
                const rows = tsvData.trim().split('\n');

                // 获取文件的表头信息（第一行）
                const headers = rows[0].split('\t');  // headers 是列名称，比如 CellID, CellType, UMAP1, UMAP2

                // 初始化数组来存储数据
                const cellIds = [];   // 存储细胞ID
                const cellTypes = []; // 存储细胞类型
                const umap1 = [];     // 存储UMAP 1坐标
                const umap2 = [];     // 存储UMAP 2坐标

                // 遍历数据行，从第二行开始（跳过表头）
                for (let i = 1; i < rows.length; i++) {
                    const row = rows[i].split('\t'); // 将每行数据按制表符分割
                    cellIds.push(row[0]);            // 将细胞ID添加到cellIds数组中
                    cellTypes.push(row[1]);          // 将细胞类型添加到cellTypes数组中
                    umap1.push(parseFloat(row[2]));  // 将UMAP 1坐标转换为浮点数
                    umap2.push(parseFloat(row[3]));  // 将UMAP 2坐标转换为浮点数
                }

                // 提取唯一的细胞类型，用于分配不同的颜色
                const uniqueCellTypes = [...new Set(cellTypes)];

                // 为每个细胞类型分配不同的颜色
                const colorPalette = echarts.color.random();  // ECharts 提供的随机颜色调色板
                const colorMapping = {};
                uniqueCellTypes.forEach((cellType, index) => {
                    // 为每个唯一的细胞类型分配一个颜色
                    colorMapping[cellType] = colorPalette[index % colorPalette.length];
                });

                // 准备 ECharts 数据：将细胞类型映射到颜色并生成散点图数据
                const seriesData = uniqueCellTypes.map(cellType => {
                    return {
                        name: cellType,
                        type: 'scatter',
                        symbolSize: 5,  // 点的大小
                        itemStyle: {
                            color: colorMapping[cellType]  // 细胞类型对应的颜色
                        },
                        data: umap1.map((x, i) => {
                            // 对于每个细胞类型，找到对应的UMAP坐标，并返回点数据
                            if (cellTypes[i] === cellType) {
                                return [x, umap2[i], cellIds[i]];  // 返回 UMAP 1, UMAP 2 和 细胞ID
                            }
                        }).filter(d => d)  // 过滤掉 undefined 项
                    };
                });

                // 配置 ECharts 图表选项
                const option = {
                    title: {
                        text: 'Single-cell UMAP Scatter Plot'
                    },
                    tooltip: {
                        trigger: 'item',
                        formatter: function (params) {
                            // 悬停提示显示细胞ID和UMAP坐标
                            return `Cell ID: ${params.data[2]}<br>UMAP1: ${params.data[0]}<br>UMAP2: ${params.data[1]}`;
                        }
                    },
                    legend: {
                        data: uniqueCellTypes,  // 显示不同细胞类型的图例
                        orient: 'vertical',
                        left: 'left'
                    },
                    xAxis: {
                        name: 'UMAP 1',  // x轴名称
                        type: 'value'
                    },
                    yAxis: {
                        name: 'UMAP 2',  // y轴名称
                        type: 'value'
                    },
                    series: seriesData  // 散点图数据
                };

                // 初始化并设置 ECharts 图表
                const chartDom = document.getElementById('main');
                const myChart = echarts.init(chartDom);
                myChart.setOption(option);  // 渲染图表
            })
            .catch(error => {
                // 错误处理
                console.error('Error loading TSV file:', error);
                alert('Failed to load the TSV file. Please check the file path.');
            });
