$(document).ready(function(){
    
    // 遍历每个.iconbox-style1元素
    $('.iconbox-style1').each(function() {
        // 保存当前元素的引用
        var $currentIconBox = $(this);
        // 获取h4标签的内容
        var title = $currentIconBox.find('h4').text();
        // 计算互动数
        $.ajax({
            url: '/calculate_interactions/',
            type: 'POST',
            data: {
                'type': title
            },
            beforeSend: function(xhr, settings) {
                // Set the CSRF token header
                xhr.setRequestHeader("X-CSRFToken", $('[name=csrfmiddlewaretoken]').val());
              },
            success: function(data) {
                
                // 更新p标签的内容
                $currentIconBox.find('p.text').text(data.count + ' Interactions');;
            }

        });


        $currentIconBox.click(function() {
            window.location.href = '/browse/?type=' + encodeURIComponent(title); // 实现页面跳转
        });
        
    });




});

