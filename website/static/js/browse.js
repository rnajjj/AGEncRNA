$('#mytab').bootstrapTable({
    title: 'Coexpression Information',
    pagination: true,//是否分页
    sidePagination: "client",
    pageNumber:1, 
    pageSize: 20,//单页记录数
    pageList: [20, 30, 50],//分页步进值
    onClickRow: function(row, $element, field) {
      // 详情页面URL是 '/detail/' 加上 row 的 id
      // 行数据中有一个 'id' 字段
      window.location.href = '/detail/' + row.id;
    },
    columns: [
          {
              title: "Name",
              field: "protein_name",
              align: "center",//水平
              valign: "middle",//垂直
              sortable: true
          },
          {
              title: "Bacteria Protein ID",
              field: "uniprot",
              align: "center",//水平
              valign: "middle",//垂直
              sortable: true,
              formatter: function(value, row, index) {
                // 如果'uniprot'字段存在且值不为空，则使用'uniprot'字段的值
                if (row.uniprot) {
                    return row.uniprot;
                }
                // 如果'uniprot'字段不存在或值为空，使用另一个字段的值，例如'alternative_field'
                else {
                    return row.ncbi; // 替换'alternative_field'为实际的字段名
                }
            }
          },
          {
              title: "Species",
              field: "species",
              align: "center",//水平
              valign: "middle",//垂直
              sortable: true,
              cellStyle: function(value, row, index, field) {
                return {
                    css: {"font-style": "italic"} // 设置字体为斜体
                };
            }
          },
          {
              title: "Interaction Pair",
              field: "human_proteins",
              sortable: true,
              order: "desc",//默认排序方式
              align: "center",//水平
              valign: "middle"//垂直
          },
          {
            title:"Method",
            field:"method",
            align:"center",
            valign:"middle",
            sortable:true
          }
      ],
});

var csrftoken = $('[name=csrfmiddlewaretoken]').val();
var min_value;
var max_value;
var species_checkedValues;
var type_checkedValues

$('document').ready(function(){
    // 列表数据
    $.getJSON("/browse_data/",function(data){
        $('#mytab').bootstrapTable('load',data.rows);
        $('#count').text(data.count);
    });

    $('#showless').hide();
    //侧边栏数据
    $.getJSON("/browse_filter/", function(data) {
        initCheckboxes(data.species, 'species', 5);
        initCheckboxes(data.types, 'types', 8); // Assuming you have a similar 'types' data structure
        checkTheCheckbox();
    });
    
      // Generic function to initialize checkboxes and handle show more/less logic
    function initCheckboxes(items, containerId, initialDisplayCount) {
        var $container = $('#' + containerId);
        var $showMoreLink = $('#showmore-' + containerId);
        var $showLessLink = $('#showless-' + containerId);
    
        // Sort items by count in descending order
        items.sort(function(a, b) {
          return b.count - a.count;
        });
    
        var totalItems = items.length;
        var hiddenItemsCount = totalItems - initialDisplayCount;
    
        // Update the "more" link text with the actual number of hidden items
        $showMoreLink.text('+' + hiddenItemsCount + ' more');
        $showLessLink.hide();
  
        // Initially add the top N items checkboxes
        for (var i = 0; i < initialDisplayCount && i < totalItems; i++) {
          $container.append(createCheckbox(items[i], containerId));
        }
    
        // Click handler for the "show more" link
        $showMoreLink.click(function(e) {
          e.preventDefault(); // Prevent the default anchor behavior
    
          // Append the remaining items checkboxes
          for (var i = initialDisplayCount; i < totalItems; i++) {
            $container.append(createCheckbox(items[i], containerId));
          }
    
          // Hide the "show more" link and show the "show less" link
          $(this).hide();
          $showLessLink.show();
        });
    
        // Click handler for the "show less" link
        $showLessLink.click(function(e) {
          e.preventDefault(); // Prevent the default anchor behavior
    
          // Remove all items and re-add the initial checkboxes
          $container.empty();
          for (var i = 0; i < initialDisplayCount && i < totalItems; i++) {
            $container.append(createCheckbox(items[i], containerId));
          }
    
          // Hide the "show less" link and show the "show more" link
          $(this).hide();
          $showMoreLink.show();
        });

       
    };
    // Function to create a checkbox for an item
    function createCheckbox(item) {
        var checkbox = $('<input>')
          .attr('type', 'checkbox')
          .attr('value', item.name)
          .addClass('filter-checkbox') // Add a class for easy selection
          .change(function() {
            // Collect all checked values from checkboxes with the same containerId
            species_checkedValues = $('#species  .filter-checkbox:checked').map(function() {
                return this.value;
            }).get();
            type_checkedValues = $('#types  .filter-checkbox:checked').map(function() {
                return this.value;
            }).get();

      
            // Send an AJAX POST request to the backend with the checked values
            $.ajax({
              url: '/browse_data/', // Your backend endpoint to handle filtering
              type: 'POST',
              data: {
                'species_checked_items': species_checkedValues,
                'type_checked_items': type_checkedValues,
                'min_value':min_value,
                'max_value':max_value,
              },
              beforeSend: function(xhr, settings) {
                // Set the CSRF token header
                xhr.setRequestHeader("X-CSRFToken", $('[name=csrfmiddlewaretoken]').val());
              },
              traditional: true,
              success: function(response) {
                // Update your table or data display here with the filtered response
                $('#mytab').bootstrapTable('load', response.rows);
                $('#count').text(response.count);
              },
              error: function(xhr, status, error) {
                console.error('Filtering failed:', error);
              }
            });
          });
      
        // Create the rest of the checkbox label
        var label = $('<label>').addClass('custom_checkbox').text(item.name)
          .append(checkbox)
          .append($('<span>').addClass('checkmark'))
          .append($('<span>').addClass('right-tags').text('(' + item.count + ')'));
      
        return label;
    }

    $(".slider-range").slider({
        range: true,
        min: 0,
        max: 10000,
        values: [0, 10000],
        slide: function (event, ui) {
            $(".amount").val(ui.values[0]);
            $(".amount2").val(ui.values[1]);
            min_value = $(".amount").val();
            max_value = $(".amount2").val();
            $.ajax({
                url: '/browse_data/', // Your backend endpoint to handle filtering
                type: 'POST',
                data: {
                  'species_checked_items': species_checkedValues,
                  'type_checked_items': type_checkedValues,
                  'min_value': min_value,
                  'max_value': max_value,
                },
                beforeSend: function(xhr, settings) {
                  // Set the CSRF token header
                  xhr.setRequestHeader("X-CSRFToken", $('[name=csrfmiddlewaretoken]').val());
                },
                traditional: true,
                success: function(response) {
                  // Update your table or data display here with the filtered response
                  $('#mytab').bootstrapTable('load', response.rows);
                  $('#count').text(response.count);
                },
                error: function(xhr, status, error) {
                  console.error('Filtering failed:', error);
                }
              });
              
        },
    });
    $(".amount").change(function () {
        $(".slider-range").slider("values", 0, $(this).val());
    });
    $(".amount2").change(function () {
        $(".slider-range").slider("values", 1, $(this).val());
    });

    // 如果存在'type'参数，则勾选对应的checkbox
    function checkTheCheckbox() {
      var urlParams = new URLSearchParams(window.location.search);
      var typeToCheck = urlParams.get('type');
      var q = urlParams.get('q');
      if (typeToCheck) {
        var checkbox = $('input[type="checkbox"][value="' + typeToCheck + '"]').prop('checked', true);
        checkbox.change();
      };
      if (q) {
        $('#search-input').val(q);
        $('.flaticon-loupe').click();
      }
      
  }


   
});

$('.flaticon-loupe').on('click', function (){
  $.ajax({
    url: '/browse_data/', // Your backend endpoint to handle filtering
    type: 'POST',
    data: {
      'q': $('#search-input').val(),
    },
    beforeSend: function(xhr, settings) {
      // Set the CSRF token header
      xhr.setRequestHeader("X-CSRFToken", $('[name=csrfmiddlewaretoken]').val());
    },
    traditional: true,
    success: function(response) {
      // Update your table or data display here with the filtered response
      $('#mytab').bootstrapTable('load', response.rows);
      $('#count').text(response.count);
      
    },
    error: function(xhr, status, error) {
      console.error('Filtering failed:', error);
    }
  });
})



